;;;; contour.lisp — Contouring algorithms
;;;;
;;;; SPDX-FileCopyrightText: Copyright (c) 2022-2024 Paul A. Patience <paul@apatience.com>
;;;; SPDX-License-Identifier: MIT

;;;* Package definition

(uiop:define-package #:cesogen/contour
  (:documentation "Contouring algorithms.
See @CESOGEN-CONTOUR.")
  (:use #:common-lisp)
  (:local-nicknames (#:mesh #:cesogen/mesh)
                    (#:serdes #:cesogen/serdes)
                    (#:a #:alexandria))
  (:import-from #:alexandria #:array-index #:array-length)
  (:import-from #:numpy-file-format)
  (:import-from #:pathname-utils)
  (:import-from #:nibbles)
  (:import-from #:mgl-pax #:defsection #:section))
(in-package #:cesogen/contour)

;;;* Documentation

(defsection @cesogen-contour (:title "Contouring algorithms")
  (contour function))

;;;* Implementation
;;;** Helpers

;;; Increments the fill pointer by EXTENSION, adjusting the vector if
;;; necessary.
(defun extend-vector (vector extension)
  (let ((new-fill-pointer (+ extension (fill-pointer vector)))
        (total-size (array-total-size vector)))
    (cond ((<= new-fill-pointer total-size)
           (setf (fill-pointer vector) new-fill-pointer)
           vector)
          (t
           (let ((new-length (min (max (floor (* 3/2 total-size))
                                       new-fill-pointer)
                                  array-dimension-limit)))
             (adjust-array vector new-length :fill-pointer new-fill-pointer))))))

;;; The vector helpers are from proximity.lisp.

(define-modify-macro divf (&rest numbers) /
  "Modify-macro for `CL:/`.")

(defmacro vreplace (v1 v2 &key (start1 0) (start2 0))
  (a:once-only (v1 v2 start1 start2)
    `(progn
       (setf (aref ,v1 (+ ,start1 0)) (aref ,v2 (+ ,start2 0))
             (aref ,v1 (+ ,start1 1)) (aref ,v2 (+ ,start2 1))
             (aref ,v1 (+ ,start1 2)) (aref ,v2 (+ ,start2 2)))
       ,v1)))

(defmacro dot (x1 y1 z1 x2 y2 z2)
  `(+ (* ,x1 ,x2) (* ,y1 ,y2) (* ,z1 ,z2)))

;;; FIXME Overflow possible...
;;; Test with safe version the performance.
(defmacro sqnorm (x y z)
  (a:once-only (x y z)
    `(dot ,x ,y ,z ,x ,y ,z)))

(defmacro vsqnorm (v &key (start 0))
  (a:once-only (v start)
    `(sqnorm
      (aref ,v (+ ,start 0))
      (aref ,v (+ ,start 1))
      (aref ,v (+ ,start 2)))))

(defmacro vnorm (v &key (start 0))
  `(sqrt (vsqnorm ,v :start ,start)))

(defmacro nvnormalize (v &key (start 0))
  "Normalize V."
  (a:once-only (v start)
    (a:with-gensyms (norm)
      `(let ((,norm (vnorm ,v :start ,start)))
         (divf (aref ,v (+ ,start 0)) ,norm)
         (divf (aref ,v (+ ,start 1)) ,norm)
         (divf (aref ,v (+ ,start 2)) ,norm)
         ,v))))

(defmacro nvnormalize* (v &key (start 0))
  "Normalize V except if its norm is zero."
  (a:once-only (v start)
    (a:with-gensyms (norm)
      `(let ((,norm (vnorm ,v :start ,start)))
         (unless (zerop ,norm)
           (divf (aref ,v (+ ,start 0)) ,norm)
           (divf (aref ,v (+ ,start 1)) ,norm)
           (divf (aref ,v (+ ,start 2)) ,norm))
         ,v))))

;;; TODO: Test with unstable lerp?
;;; Also, this should probably be put into a more general vmap-into.
(defmacro vlerp-into (out v1 v2 a &key (out-start 0) (start1 0) (start2 0))
  "Linear interpolate between V1 and V2 with interpolation coefficient A."
  (a:once-only (out v1 v2 a out-start start1 start2)
    `(progn
       (setf (aref ,out (+ ,out-start 0))
             (a:lerp ,a (aref ,v1 (+ ,start1 0)) (aref ,v2 (+ ,start2 0)))
             (aref ,out (+ ,out-start 1))
             (a:lerp ,a (aref ,v1 (+ ,start1 1)) (aref ,v2 (+ ,start2 1)))
             (aref ,out (+ ,out-start 2))
             (a:lerp ,a (aref ,v1 (+ ,start1 2)) (aref ,v2 (+ ,start2 2))))
       ,out)))

;;; TODO: Check that the results are similar to central difference.
(declaim (ftype (function (mesh:uniform-mesh (simple-array double-float (*)))
                          (values (simple-array double-float (*)) &optional))
                field-gradient))
(defun field-gradient (grid field)
  "Compute the gradient of FIELD."
  (declare (optimize speed))
  (let ((spacing (mesh:spacing grid))
        (dimensions (mesh:dimensions grid))
        (gradient (make-array (* 3 (length field)) :element-type 'double-float)))
    (declare ((simple-array double-float (3)) spacing)
             ((simple-array array-length (3)) dimensions))
    (let* ((nc (aref dimensions 0))
           (nr (aref dimensions 1))
           (ns (aref dimensions 2))
           (nc*nr (* nc nr))
           (sc (aref spacing 0))
           (sr (aref spacing 1))
           (ss (aref spacing 2))
           (fi 0)
           (gi 0))
      (declare (array-index nc*nr fi gi))
      (symbol-macrolet ((hc 1)
                        (hr nc)
                        (hs nc*nr))
        (loop for s below (aref dimensions 2) for central-s = (< 0 s (1- ns)) do
          (loop for r below (aref dimensions 1) for central-r = (< 0 r (1- nr)) do
            (loop for c below (aref dimensions 0) for central-c = (< 0 c (1- nc)) do
              (cond
                ;; Tetrahedron technique, described by Inigo Quilez [1]
                ;; with a short snippet of GLSL which calculates the
                ;; normal of an SDF at a point.
                ;; Here it is expanded.
                ;;
                ;; We do not actually save two function calls here
                ;; compared to central differences because the field is
                ;; precomputed.
                ;;
                ;; (I would say this cannot be considered a derivative
                ;; work, since the algorithm cannot sensibly be
                ;; implemented differently, and in fact GLSL and Common
                ;; Lisp are quite different so this looks little like
                ;; Inigo Quilez's implementation, but just in case,
                ;; Inigo Quilez's implementation is MIT-licensed
                ;; anyway.)
                ;;
                ;; [1]: https://iquilezles.org/articles/normalsSDF/
                ((and central-c central-r central-s)
                 (let ((f1 (aref field (+ fi (+ hc) (- hr) (- hs))))
                       (f2 (aref field (+ fi (- hc) (- hr) (+ hs))))
                       (f3 (aref field (+ fi (- hc) (+ hr) (- hs))))
                       (f4 (aref field (+ fi (+ hc) (+ hr) (+ hs)))))
                   (setf (aref gradient (+ gi 0)) (* 1/4 (+ (+ f1) (- f2) (- f3) (+ f4)))
                         (aref gradient (+ gi 1)) (* 1/4 (+ (- f1) (- f2) (+ f3) (+ f4)))
                         (aref gradient (+ gi 2)) (* 1/4 (+ (- f1) (+ f2) (- f3) (+ f4))))))
                ;; Standard finite differences
                (t
                 (labels ((difference-aux (forward-step backward-step)
                            (- (aref field (+ fi forward-step))
                               (aref field (- fi backward-step))))
                          (difference (coord-offset central step spacing)
                            (cond (central
                                   (/ (difference-aux step step) (* 2 spacing)))
                                  ((<= coord-offset 0)
                                   (/ (difference-aux step 0) spacing))
                                  (t
                                   (/ (difference-aux 0 step) spacing)))))
                   (declare (inline difference-aux difference))
                   (setf (aref gradient (+ gi 0)) (difference c central-c hc sc)
                         (aref gradient (+ gi 1)) (difference r central-r hr sr)
                         (aref gradient (+ gi 2)) (difference s central-s hs ss)))))
              (incf fi)
              (incf gi 3))))))
    gradient))

#+(or)                                  ; DEBUG
(let* ((mesh (mesh:make-uniform-mesh #(0 0 0 1 1 1) :spacing #(4d-1 4d-1 4d-1)))
       (origin (mesh:origin mesh))
       (spacing (mesh:spacing mesh))
       (dimensions (mesh:dimensions mesh))
       (field (make-array (* (aref dimensions 0)
                             (aref dimensions 1)
                             (aref dimensions 2))
                          :element-type 'double-float)))
  (let ((point (make-array 3 :element-type 'double-float))
        (i 0))
    (setf (aref point 2) (aref origin 2))
    (loop repeat (aref dimensions 2) do
      (setf (aref point 1) (aref origin 1))
      (loop repeat (aref dimensions 1) do
        (setf (aref point 0) (aref origin 0))
        (loop repeat (aref dimensions 0) do
          (setf (aref field i) (funcall #'cesogen/fields:gyroid point))
          (incf i)
          (incf (aref point 0) (aref spacing 0)))
        (incf (aref point 1) (aref spacing 1)))
      (incf (aref point 2) (aref spacing 2))))
  (field-gradient mesh field))

;;;** Contouring

(declaim (ftype (function (mesh:uniform-mesh
                           (or function vector)
                           &key (:method (member :tmc :mt :vtk-mc)))
                          (values mesh:triangle-mesh &optional))
                contour))
(defun contour (grid field &key (method :tmc))
  "Contour the FIELD defined on GRID.

This operation is also variously termed the polygonization, extraction,
generation or reconstruction of isosurfaces or implicit surfaces (for
the 3D case)."
  (let* ((origin (mesh:origin grid))
         (spacing (mesh:spacing grid))
         (dimensions (mesh:dimensions grid))
         (values (etypecase field
                   (function
                    (make-array (* (aref dimensions 0)
                                   (aref dimensions 1)
                                   (aref dimensions 2))
                                :element-type 'double-float))
                   ((simple-array double-float (*)) field)
                   (vector (map '(vector double-float)
                                (lambda (f) (coerce f 'double-float))
                                field)))))
    (declare ((simple-array double-float (3)) origin spacing)
             ((simple-array array-length (3)) dimensions))
    (when (functionp field)
      (locally (declare (optimize speed))
        (let ((point (make-array 3 :element-type 'double-float))
              (i 0))
          (declare (dynamic-extent point))
          (setf (aref point 2) (aref origin 2))
          (loop repeat (aref dimensions 2) do
            (setf (aref point 1) (aref origin 1))
            (loop repeat (aref dimensions 1) do
              (setf (aref point 0) (aref origin 0))
              (loop repeat (aref dimensions 0) do
                (setf (aref values i) (funcall field point))
                (incf i)
                (incf (aref point 0) (aref spacing 0)))
              (incf (aref point 1) (aref spacing 1)))
            (incf (aref point 2) (aref spacing 2))))))
    (let* ((nc (+ 2 (aref dimensions 0)))
           (nr (+ 2 (aref dimensions 1)))
           (ns (+ 2 (aref dimensions 2)))
           (closed-values               ; with closed ends
             (make-array (* nc nr ns) :element-type 'double-float
                                      :initial-element most-positive-double-float)))
      (locally (declare (optimize speed))
        (loop with i fixnum = (+ 1 nc (the fixnum (* nc nr)))
              for j below (length values)
              with c fixnum = 1
              with r fixnum = 1
              do (setf (aref closed-values i) (aref values j))
                 (incf i)
                 (incf c)
                 (when (>= c (1- nc))
                   (incf i 2)
                   (setf c 1)
                   (incf r)
                   (when (>= r (1- nr))
                     (incf i nc)
                     (incf i nc)
                     (setf r 1)))))
      (ecase method
        (:tmc
         (multiple-value-bind (points cells)
             (polygonize/tmc closed-values
                             (make-instance
                              'mesh:uniform-mesh
                              :origin (map '(vector double-float) #'- origin spacing)
                              :spacing spacing
                              :dimensions (make-array 3 :element-type 'array-length
                                                        :initial-contents (list nc nr ns)))
                             0d0)
           (mesh:make-triangle-mesh points cells)))
        (:mt
         (multiple-value-bind (points cells)
             (polygonize closed-values
                         (make-instance
                          'mesh:uniform-mesh
                          :origin (map '(vector double-float) #'- origin spacing)
                          :spacing spacing
                          :dimensions (make-array 3 :element-type 'array-length
                                                    :initial-contents (list nc nr ns)))
                         0d0)
           (mesh:make-triangle-mesh points cells)))
        (:vtk-mc                        ; Implementation of Lorensen's algorithm
         (uiop:with-temporary-file (:pathname values-file :type "npy")
           (numpy-file-format:store-array closed-values values-file)
           (uiop:with-temporary-file (:pathname points-file :type "npy")
             (uiop:with-temporary-file (:pathname cells-file :type "npy")
               (let ((cmd (list "python" "-c"
                                ;; The mesh is returned with flipped normals,
                                ;; so negate the values array when reading.
                                (format
                                 nil
                                 "import numpy as np~@
                                  import pyvista as pv~@
                                  grid = pv.ImageData(dimensions=(~A, ~A, ~A), ~
                                                      spacing=(~,,,,,,'EE, ~,,,,,,'EE, ~,,,,,,'EE), ~
                                                      origin=(~,,,,,,'EE, ~,,,,,,'EE, ~,,,,,,'EE))~@
                                  grid.point_data['values'] = -np.load(~S)~@
                                  mesh = grid.contour([0], method='marching_cubes')~@
                                  np.save(~S, np.require(mesh.points.flatten(), dtype=np.float64), ~
                                          allow_pickle=False)~@
                                  np.save(~S, mesh.faces.reshape(-1,4)[:,1:].flatten(), ~
                                          allow_pickle=False)~%"
                                 nc nr ns
                                 (aref spacing 0) (aref spacing 1) (aref spacing 2)
                                 (- (aref origin 0) (aref spacing 0))
                                 (- (aref origin 1) (aref spacing 1))
                                 (- (aref origin 2) (aref spacing 2))
                                 (pathname-utils:native-namestring values-file)
                                 (pathname-utils:native-namestring points-file)
                                 (pathname-utils:native-namestring cells-file)))))
                 (uiop:run-program cmd :error-output *error-output*)
                 (make-instance 'mesh:triangle-mesh
                                :points (numpy-file-format:load-array points-file)
                                :cells (coerce (numpy-file-format:load-array cells-file)
                                               '(vector array-index))))))))))))

;;;* FIXME Check the rest
;;; Maybe don't keep all the documentation, put it as comments instead.

(defsection @mt-manual (:title "Marching tetrahedra manual")
  "The ISORFGEN/POLYGONIZE/MT package provides implementations of various
versions of the isorsurface extraction algorithm called marching
tetrahedra.
This package is reexported by ISORFGEN/POLYGONIZE, which is reexported
by ISORFGEN, but it may also be used separately.

This manual starts by presenting the polygonization API, which is all
that is really necessary to begin using this package.
Following that section are descriptions of the various algorithms
implemented in this package, including some implementation details."
  (@mt-polygonize section)
  (@mt-standard section)
  (@mt-regularized section)
  (@mt-references section))

;;;* Standard marching tetrahedra

;;; TODO Essentially, try to keep generic stuff in this section,
;;; regularized-specific stuff in the regularized section, and unifying
;;; API in the API section.
;;; I don't think it's necessary to have completely different versions,
;;; like write-mesh/binary and write-mesh/ascii, since unlike those
;;; (which are completely different, except for the looping), I think
;;; regularized marching tetrahedra just adds a step somewhere.
;;; Anyway, I'll see what I decide when I start implementing that one.
;;;
;;; TODO test with eps of meshing.jl, and also with none.
;;; TODO polygonize-into check if map-into allows extensible arrays, etc.
;;; Should I allow extensible but ignore fill pointer?
;;; Set fill pointer after?
;;; What does maphash-into do?
;;;
;;; TODO Search for other references that I may have used?
;;; TODO Remember the lisp marcubes and also takagi's, for referencing in
;;; mc package.
;;;
;;; TODO Make sure I try to mention all sources of inspiration, e.g., if
;;; I do anything with the eps of meshing.jl.
;;;
;;; FIXME x0y0z0/111 for cube?? No!!
;;; x0,y0,z0,x7,y7,z7 to indicate first and last.
;;;
;;; TODO Should I swap do-grid and do-grid* versions?
;;; Well, maybe not with do-grid, but who is ever going to use do-grid-cubes?
;;;
;;; The grid functions need starred versions, because they are relatively
;;; big changes, i.e., the lambdas take different arguments.
;;; Whereas with polygonize-into, I could easily have an :EXTEND
;;; argument, which just adds after the fill pointer.
;;; (Or maybe just a :FILL-POINTER argument).
;;; That would be very clean, since it would check it right at the
;;; beginning and we can inline whatever is necessary.
;;;
;;; Bleh, whatever, I put the star beside the slower versions, meaning be
;;; careful when you use them.
;;; Make sure you wanted that much memory usage.

;;; FIXME multiple point indices???
;;; Non manifold??? Meshlab doesn't find them.
;;; TODO Default push extend size?
;;; TODO Original article...?
;;; Maybe the regularized version mentions it.
;;; polygonize-into-extend should be the name.
;;;
;;; Bump factor?? My interp does the opposite and folds onto the grid vertices.
;;;
;;; Ugh, I should put some comments.
;;; I don't want to be completely confused when I come back in the future.

;;; Apparently there's a better interpolation.
;;; See the webpage.
;;; I read it and don't really see much of a difference.
;;; They swap the points around if one is less everywhere than the
;;; other.
;;;
;;; INDEXED MESH is another name for shared vertex/face vertex.
;;; Wavefront OBJ format has verts first, faces next. (actually the order doesn't matter. it can be interleaved.)
;;;
;;;
;;; FIXME Maybe more logical to pass grid after isovalue?
;;; In POLYGONIZE-INTO, i0, i1, etc., appear after isovalue.
;;; It would be impractical to pass them before.

;;; TODO Show the cases in a SERAPEUM:EXAMPLE.
;;; Or actually in the docstring.
#+(or)
(progn
  (let ((all (s:collecting
               (dolist (elts '(((0 0 0) (1 3 2))
                               ((1 1 1) (0 2 3))
                               ((0 0 1 1 0 1) (3 2 3 3 2 2))
                               ((2 2 2) (0 3 1))
                               ((0 0 2 0 2 2) (1 3 3 1 3 1))
                               ((1 2 1 1 2 2) (0 3 3 0 0 3))
                               ((0 2 1) (3 3 3))))
                 (dolist (elt '((0 3 1 5)
                                (0 3 5 7)
                                (0 4 7 5)
                                (0 7 2 3)
                                (0 7 4 2)
                                (6 7 2 4)))
                   (dolist (a (mapcar (lambda (a) (list (elt elt (first a)) (elt elt (second a))))
                                      (mapcar #'list (first elts) (second elts))))
                     (collect a)))))))
    (setf all (mapcar (lambda (a) (destructuring-bind (a b) a (list (min a b) (max a b)))) all))
    (setf all (remove-duplicates all :test #'equal))
    (setf all (mapcar (lambda (a) (apply #'logxor a)) all))
    (format t "~A~%" all))
  nil)

(defsection @mt-standard (:title "Standard marching tetrahedra")
  "Marching tetrahedra iterates over the tetrahedra of the cubes of a
grid, generating triangular faces according to where the isosurface
intersects the tetrahedra.

The vertices of a cube are numbered as in ISORFGEN/GRID (see
ISORFGEN/GRID:@GRID-CUBES), and the vertices of a tetrahedron are
numbered as follows (the edge between vertices 1 and 3 is above the edge
between 0 and 2, i.e., it sticks out of the page (or screen)):


```
    0
   ╱│╲
  ╱ │ ╲
 ╱  │  ╲
3───────1
 ╲  │  ╱
  ╲ │ ╱
   ╲│╱
    2
```

Marching tetrahedra fills the tetrahedron with up to two triangular
faces depending on where the isosurface intersects with it.
The triangles' vertices are interpolated according to where the
isosurface intersects the tetrahedron; in other words, the closer the
isosurface is to a given vertex, the closer the resulting vertex of the
triangle will be to that vertex.
The different ways the isosurface can pass through a tetrahedron are
encoded in a (4-bit) bitmask whose bits correspond to tetrahedron
vertices.
Enabled bits in the bitmask indicate that the corresponding tetrahedron
vertex is located inside the isosurface.
The following diagram lists the possible bitmasks (except for 0b0000 and
0b1111, which occur when the tetrahedron is fully outside or fully
inside the isosurface, and in which case no faces are generated) and
their corresponding tetrahedra:

```
0b0001   0b0010   0b0011   0b0100   0b0101   0b0110   0b0111
   ○        ●        ○        ●        ○        ●        ○
  ╱│╲      ╱│╲      ╱│╲      ╱│╲      ╱│╲      ╱│╲      ╱│╲
 ╱ │ ╲    ╱ │ ╲    ╱ │ ╲    ╱ │ ╲    ╱ │ ╲    ╱ │ ╲    ╱ │ ╲
●─────●  ●─────○  ●─────○  ●─────●  ●─────●  ●─────○  ●─────○
 ╲ │ ╱    ╲ │ ╱    ╲ │ ╱    ╲ │ ╱    ╲ │ ╱    ╲ │ ╱    ╲ │ ╱
  ╲│╱      ╲│╱      ╲│╱      ╲│╱      ╲│╱      ╲│╱      ╲│╱
   ●        ●        ●        ○        ○        ○        ○
0b1110   0b1101   0b1100   0b1011   0b1010   0b1001   0b1000
```

The hollow and filled circles indicate different sides of the
isosurface, and the two rows of masks indicate which circles are on
which side.
The hollow circles are located inside the isosurface for the top row of
masks, and outside for the bottom row.
For example, 0b0011 indicates that (the hollow) vertices 0 and 1 of the
tetrahedron are inside the isosurface, but 0b1100 indicates that (the
filled) vertices 2 and 3 are inside.
The cases where two vertices are inside and two are outside require two
triangles rather than one.

The triangles are chosen such that all face normals point towards the
outside of the isosurface.
It's tricky to visualize from the diagram above; drawing on paper can
help.
But for example, with 0b0100, we need to interpolate on the 20, 21 and
23 edges.
The order must be such that the right-hand rule points outside, i.e.,
towards the three filled circles.
Also note that the 20 edge is below the 13 edge; this is important.
The triangle can be 21, 20, 23; or 20, 23, 21; or even 23, 21, 20;
rotating them doesn't change the orientation of the normal.
The rest of the cases are covered in
ISORFGEN/POLYGONIZE/MT::POLYGONIZE-INTO/TETRAHEDRON
(an unexported function).

The polygonization function returns an indexed mesh (or shared vertex
representation, or maybe face-vertex mesh).
The lookup of existing vertices is fast because they are stored in a
hash table indexed by a unique edge identifier.
Each tetrahedron edge in the grid will always be interpolated in the
exact same way, so the edges are enough to identify every vertex.
The combination of row-major index of the edge's first vertex (i.e., of
smallest index in the cube) and the edge in the cube are enough to
uniquely identify all the edges of the grid.
Edges in the cube can be identified by the sorted pair of indices of the
cube vertices (i.e., 0 to 7) composing the edge, which corresponds to
the edge direction.
The edge direction can be arbitrarily defined, for example saying the +x
direction is 0, the +y direction is 1, etc.
With lexicographically numbered cube vertices, the edge direction can be
chosen as the bitwise XOR of the indices making up the edge.
In this case, the edge direction is a bitmask of the axes along which
the edge varies (positively or negatively): 0b001 means along the
x-axis, 0b010 means along the y-axis, and 0b100 means along the z-axis.")

;;; TODO Test with point vector instead of x/y/z, and check the
;;; performance.
;;; If it's good, then make a do-grid macro and do-grid-cubes.
;;; I'd reuse them for other parts in this file.
;;; No sense in having do-grid-tetrahedra, since it's additional indices
;;; for no reason.
;;; Hah, I'll finally know how good the performance is with double floats.
;;;
;;; Indices first or second?
;;; vdo has them first, but faces is second.
;;; Wait, why not just pass the indices?
;;; Ah, because it's a uniform grid.
;;;
;;; vdo each is the counter.
;;; faces,verts is face indices into verts.
;;; here it would be the index of the corners.
;;; if it were a structured grid, could just provide indices.
;;;
;;; isorfgen/mesh:do-mesh was returning just the faces.
;;; you can then index pretty easily.
(defmacro do-grid-cubes ((indices points origin spacing dimensions) &body body)
  (a:with-gensyms (nc nr nc*nr i0 i4 c r x1 y1 z1 x2 y2 z2)
    `(loop
       with ,indices = (make-array 8 :element-type 'array-index)
       with ,points = (make-array (* 8 3) :element-type 'double-float)
       with ,nc = (aref ,dimensions 0)
       with ,nr = (aref ,dimensions 1)
       with ,nc*nr fixnum = (* ,nc ,nr)
       with ,i0 fixnum = 0
       with ,c fixnum = 0
       with ,r fixnum = 0
       for ,z1 double-float = (aref ,origin 2) then ,z2
       for ,z2 double-float = (+ ,z1 (aref ,spacing 2))
       repeat (1- (aref ,dimensions 2))
       do (loop
            for ,y1 double-float = (aref ,origin 1) then ,y2
            for ,y2 double-float = (+ ,y1 (aref ,spacing 1))
            repeat (1- ,nr)
            do (loop
                 for ,x1 double-float = (aref ,origin 0) then ,x2
                 for ,x2 double-float = (+ ,x1 (aref ,spacing 0))
                 for ,i4 fixnum = (+ ,i0 ,nc*nr)
                 repeat (1- ,nc)
                 do (setf (aref ,points 0) ,x1 (aref ,points 1) ,y1 (aref ,points 2) ,z1
                          (aref ,points 3) ,x2 (aref ,points 4) ,y1 (aref ,points 5) ,z1
                          (aref ,points 6) ,x1 (aref ,points 7) ,y2 (aref ,points 8) ,z1
                          (aref ,points 9) ,x2 (aref ,points 10) ,y2 (aref ,points 11) ,z1
                          (aref ,points 12) ,x1 (aref ,points 13) ,y1 (aref ,points 14) ,z2
                          (aref ,points 15) ,x2 (aref ,points 16) ,y1 (aref ,points 17) ,z2
                          (aref ,points 18) ,x1 (aref ,points 19) ,y2 (aref ,points 20) ,z2
                          (aref ,points 21) ,x2 (aref ,points 22) ,y2 (aref ,points 23) ,z2
                          (aref ,indices 0) ,i0
                          (aref ,indices 1) (+ ,i0 1)
                          (aref ,indices 2) (+ ,i0 ,nc)
                          (aref ,indices 3) (+ ,i0 1 ,nc)
                          (aref ,indices 4) ,i4
                          (aref ,indices 5) (+ ,i4 1)
                          (aref ,indices 6) (+ ,i4 ,nc)
                          (aref ,indices 7) (+ ,i4 1 ,nc))
                    ;; FIXME The locally position can't declare other args.
                    (locally ,@body)
                    (incf ,i0)
                    (when (>= (incf ,c) (1- ,nc))
                      (incf ,i0)
                      (setf ,c 0)
                      (when (>= (incf ,r) (1- ,nr))
                        (incf ,i0 ,nc)
                        (setf ,r 0))))))))

;;; FIXME optimize more
(declaim (ftype (function ((vector double-float)
                           (vector array-index)
                           hash-table
                           (simple-array double-float (*))
                           double-float
                           array-index
                           array-index
                           array-index
                           array-index
                           (simple-array double-float (*))
                           (simple-array array-index (*)))
                          (values null &optional))
                polygonize-into/tetrahedron))
(defun polygonize-into/tetrahedron (vertices faces vertex-table field isovalue
                                    i0 i1 i2 i3 cube cube-indices)
  (declare (optimize speed))
  (labels ((interp (ii jj)
             (declare (type (integer 0 7) ii jj))
             (let* ((edge-dir (logxor ii jj))
                    (edge (+ edge-dir (the fixnum (* 8 (aref cube-indices (min ii jj)))))))
               (a:when-let ((id (gethash edge vertex-table)))
                 (return-from interp id))
               (let* ((f1 (aref field (aref cube-indices ii)))
                      (f2 (aref field (aref cube-indices jj)))
                      (3i (* 3 ii)) (3j (* 3 jj))
                      (x1 (aref cube 3i)) (y1 (aref cube (+ 1 3i))) (z1 (aref cube (+ 2 3i)))
                      (x2 (aref cube 3j)) (y2 (aref cube (+ 1 3j))) (z2 (aref cube (+ 2 3j)))
                      (numer 0d0) (denom 0d0))
                 (declare (double-float numer denom))
                 (macrolet ((push-coords (x y z vertices)
                              `(progn (vector-push-extend ,x ,vertices)
                                      (vector-push-extend ,y ,vertices)
                                      (vector-push-extend ,z ,vertices))))
                   (cond ((< (abs (setf numer (- isovalue f1))) 1e-5)
                          (push-coords x1 y1 z1 vertices))
                         ((< (abs (- isovalue f2)) 1e-5)
                          (push-coords x2 y2 z2 vertices))
                         ((< (abs (setf denom (- f2 f1))) 1e-5)
                          (push-coords x1 y1 z1 vertices))
                         (t (let ((inter (/ numer denom)))
                              (push-coords (a:lerp inter x1 x2)
                                           (a:lerp inter y1 y2)
                                           (a:lerp inter z1 z2) vertices))))
                   (setf (gethash edge vertex-table)
                         (hash-table-count vertex-table)))))))
    (macrolet ((tetrahedron-mask (&rest tetrahedron)
                 (a:with-gensyms (mask)
                   `(let ((,mask 0))
                      (declare (type (integer 0 15) ,mask))
                      ,@(loop for i from 0 for ti in tetrahedron collect
                              `(when (< (aref field (aref cube-indices ,ti)) isovalue)
                                 (setf ,mask (logior ,mask (ash 1 ,i)))))
                      ,mask)))
               (push-interpolated ((&rest tetrahedron) faces &body mask-cases)
                 (labels ((swap-orientation (indices)
                            (loop for head = indices then tail
                                  for (a b c . tail) = head
                                  while head append (list a c b)))
                          ;; TODO Actually, more like in/out than lower/upper.
                          (interp-face (lower upper)
                            (a:when-let ((lower (mapcar (a:rcurry #'nth tetrahedron) lower))
                                         (upper (mapcar (a:rcurry #'nth tetrahedron) upper)))
                              `(,@(loop for i from 0 for l in lower for u in upper
                                        collect
                                        (or (loop for j from i above 0
                                                  for ll in lower for uu in upper
                                                  when (and (eql l ll) (eql u uu))
                                                    return `(vector-push-extend
                                                             (aref ,faces (- (length ,faces) ,j))
                                                             ,faces))
                                            `(vector-push-extend (interp ,l ,u) ,faces)))))))
                   `(ecase (tetrahedron-mask ,@tetrahedron)
                      ((0 15))
                      ,@(loop for i from 1 for j from 14 downto 8 for (lower upper) in mask-cases
                              collect `(,i ,@(interp-face lower upper))
                              collect `(,j ,@(interp-face (swap-orientation lower)
                                                          (swap-orientation upper))))))))
      (push-interpolated (i0 i1 i2 i3) faces
                         ((0 0 0) (1 3 2))
                         ((1 1 1) (0 2 3))
                         ((0 0 1 1 0 1) (3 2 3 3 2 2))
                         ((2 2 2) (0 3 1))
                         ((0 0 2 0 2 2) (1 3 3 1 3 1))
                         ((1 2 1 1 2 2) (0 3 3 0 0 3))
                         ((0 2 1) (3 3 3)))))
  nil)

;;;* Regularized marching tetrahedra

(defsection @mt-regularized (:title "Regularized marching tetrahedra")
  "Regularized marching tetrahedra is a variation of marching tetrahedra
that combines a smoothing phase into the algorithm, instead of requiring
users to smooth the mesh in a postprocessing step.")

;;;* Polygonize API

(defsection @mt-polygonize (:title "The polygonize API")
  (polygonize-into function))

;;; FIXME API
;;; Accept only flat vectors, or rather copy them.
;;; FIXME uniform mesh dimensions array-length?
;;; Probably.
(declaim (ftype (function ((simple-array double-float (*))
                           mesh:uniform-mesh double-float)
                          (values (simple-array double-float (*))
                                  (simple-array array-index (*)) &optional))
                polygonize))
(defun polygonize (field grid isovalue)
  (declare (optimize speed))
  (let ((vertices (make-array 0 :element-type 'double-float :adjustable t :fill-pointer 0))
        (faces (make-array 0 :element-type 'a:array-index :adjustable t :fill-pointer 0))
        (vertex-table (make-hash-table :test 'eql))
        (origin (mesh:origin grid))
        (spacing (mesh:spacing grid))
        (dimensions (mesh:dimensions grid)))
    (declare ((simple-array double-float (3)) origin spacing)
             ((simple-array array-length (3)) dimensions))
    (when (array-has-fill-pointer-p faces) (setf (fill-pointer faces) 0))
    (when (array-has-fill-pointer-p vertices) (setf (fill-pointer vertices) 0))
    (do-grid-cubes (indices corners origin spacing dimensions)
      (polygonize-into/tetrahedron vertices faces vertex-table field isovalue
                                   0 3 1 5 corners indices)
      (polygonize-into/tetrahedron vertices faces vertex-table field isovalue
                                   0 3 5 7 corners indices)
      (polygonize-into/tetrahedron vertices faces vertex-table field isovalue
                                   0 4 7 5  corners indices)
      (polygonize-into/tetrahedron vertices faces vertex-table field isovalue
                                   0 7 2 3 corners indices)
      (polygonize-into/tetrahedron vertices faces vertex-table field isovalue
                                   0 7 4 2 corners indices)
      (polygonize-into/tetrahedron vertices faces vertex-table field isovalue
                                   6 7 2 4 corners indices))
    ;; FIXME Test without copying.
    (values (copy-seq vertices) (copy-seq faces))))

;;;* References

(defsection @mt-references (:title "References")
  "The following are some helpful references with an accompanying
description of each:

- http://paulbourke.net/geometry/polygonise/:
  The classic reference for marching tetrahedra (and marching cubes).
  The vertices of the tetrahedra composing a cube used in
  ISORFGEN/POLYGONIZE/MT are based on this reference, but adjusted for
  the different numbering of cube vertices (the tetrahedra are numbered
  in the same way, though), and further adjusted to orient all faces
  with normals pointing outside of the isosurface
  (the latter adjustment performed through debugging by
  opening meshes with FreeCAD, as I don't quite understand how the
  tetrahedra are supposed to be chosen).

  (To convert from the reference's cube numbering to this package's,
  ROTATEF the indices 1, 2, 3, and also the indices 5, 6, 7.)

  The triangle cases, though initially based on this reference as well,
  bear little similarity to it anymore: they were changed to explicitly
  group the inside and outside vertices, and also reoriented where
  necessary to obtain well oriented faces.
  The interpolation is practically identical in execution, though it is
  using the version touted as inferior (I haven't tried the supposed
  improvement).

  Also contains link to published articles on the subject.

- https://github.com/Calvin-L/MarchingTetrahedrons:
  A simple implementation of marching tetrahedra in C++, which allowed
  me to solve the case of the missing faces — where in an early version
  of ISORFGEN/POLYGONIZE/MT, faces were missing when they should have
  been present, perhaps being generated elsewhere instead — and learn
  the importance of the ordering of the cube vertices (an incorrect
  order of which was causing the missing faces).

- https://github.com/JuliaGeometry/Meshing.jl:
  A library implementing marching tetrahedra and some other isosurface
  extraction algorithms in Julia.
  It is from this library that I learned that the edges can be used to
  uniquely identify interpolated points, because they will always be
  interpolated in exactly the same way for a given edge.
  So, like Meshing.jl, ISORFGEN/POLYGONIZE/MT uses the edges to
  efficiently look up existing points, but the lexicographic vertex
  numbering of ISORFGEN/POLYGONIZE/MT allows the edge calculation logic
  to be far simpler than Meshing.jl's.")

;;;* Roberto Grosso marching cubes
;;;
;;; BSD-2 or MIT licensed (waiting on clarification)
;;;
;;; TODO: What does quitte mean?

(a:define-constant +mc-edge-cases+
    (make-array
     256
     :element-type '(unsigned-byte 16)
     :initial-contents
     '(0 265 515 778 2060 2309 2575 2822
       1030 1295 1541 1804 3082 3331 3593 3840
       400 153 915 666 2460 2197 2975 2710
       1430 1183 1941 1692 3482 3219 3993 3728
       560 825 51 314 2620 2869 2111 2358
       1590 1855 1077 1340 3642 3891 3129 3376
       928 681 419 170 2988 2725 2479 2214
       1958 1711 1445 1196 4010 3747 3497 3232
       2240 2505 2755 3018 204 453 719 966
       3270 3535 3781 4044 1226 1475 1737 1984
       2384 2137 2899 2650 348 85 863 598
       3414 3167 3925 3676 1370 1107 1881 1616
       2800 3065 2291 2554 764 1013 255 502
       3830 4095 3317 3580 1786 2035 1273 1520
       2912 2665 2403 2154 876 613 367 102
       3942 3695 3429 3180 1898 1635 1385 1120
       1120 1385 1635 1898 3180 3429 3695 3942
       102 367 613 876 2154 2403 2665 2912
       1520 1273 2035 1786 3580 3317 4095 3830
       502 255 1013 764 2554 2291 3065 2800
       1616 1881 1107 1370 3676 3925 3167 3414
       598 863 85 348 2650 2899 2137 2384
       1984 1737 1475 1226 4044 3781 3535 3270
       966 719 453 204 3018 2755 2505 2240
       3232 3497 3747 4010 1196 1445 1711 1958
       2214 2479 2725 2988 170 419 681 928
       3376 3129 3891 3642 1340 1077 1855 1590
       2358 2111 2869 2620 314 51 825 560
       3728 3993 3219 3482 1692 1941 1183 1430
       2710 2975 2197 2460 666 915 153 400
       3840 3593 3331 3082 1804 1541 1295 1030
       2822 2575 2309 2060 778 515 265 0))
  :test 'equalp
  :documentation "Edges which have to be intersected.
Indexed by marching cubes case.")

(a:define-constant +mc-triangle-cases+
    (make-array
     4096
     :element-type '(signed-byte 8)
     :initial-contents
     '(-1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1 ; quitte: 0 ↔ mc: 0, class rep: 0
       0 3 8 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1    ; quitte: 1 ↔ mc: 1, class rep: 1
       0 9 1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1    ; quitte: 2 ↔ mc: 2, class rep: 1
       1 3 8 9 1 8 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1       ; quitte: 3 ↔ mc: 3, class rep: 3
       3 2 11 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1   ; quitte: 4 ↔ mc: 8, class rep: 1
       0 2 11 8 0 11 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1     ; quitte: 5 ↔ mc: 9, class rep: 3
       1 0 9 2 11 3 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1      ; quitte: 6 ↔ mc: 10, class rep: 6
       1 2 11 1 11 9 9 11 8 -1 -1 -1 -1 -1 -1 -1       ; quitte: 7 ↔ mc: 11, class rep: 7
       1 10 2 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1   ; quitte: 8 ↔ mc: 4, class rep: 1
       0 3 8 1 10 2 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1      ; quitte: 9 ↔ mc: 5, class rep: 6
       9 10 2 0 9 2 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1      ; quitte: 10 ↔ mc: 6, class rep: 3
       2 3 8 2 8 10 10 8 9 -1 -1 -1 -1 -1 -1 -1        ; quitte: 11 ↔ mc: 7, class rep: 7
       3 1 10 11 3 10 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1    ; quitte: 12 ↔ mc: 12, class rep: 3
       0 1 10 0 10 8 8 10 11 -1 -1 -1 -1 -1 -1 -1      ; quitte: 13 ↔ mc: 13, class rep: 7
       3 0 9 3 9 11 11 9 10 -1 -1 -1 -1 -1 -1 -1       ; quitte: 14 ↔ mc: 14, class rep: 7
       9 10 8 10 11 8 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1    ; quitte: 15 ↔ mc: 15, class rep: 15
       4 8 7 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1    ; quitte: 16 ↔ mc: 16, class rep: 1
       4 0 3 7 4 3 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1       ; quitte: 17 ↔ mc: 17, class rep: 3
       0 9 1 8 7 4 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1       ; quitte: 18 ↔ mc: 18, class rep: 6
       4 9 1 4 1 7 7 1 3 -1 -1 -1 -1 -1 -1 -1          ; quitte: 19 ↔ mc: 19, class rep: 7
       8 7 4 3 2 11 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1      ; quitte: 20 ↔ mc: 24, class rep: 6
       11 7 4 11 4 2 2 4 0 -1 -1 -1 -1 -1 -1 -1        ; quitte: 21 ↔ mc: 25, class rep: 7
       9 1 0 8 7 4 2 11 3 -1 -1 -1 -1 -1 -1 -1         ; quitte: 22 ↔ mc: 26, class rep: 22
       4 11 7 9 11 4 9 2 11 9 1 2 -1 -1 -1 -1          ; quitte: 23 ↔ mc: 27, class rep: 23
       1 10 2 8 7 4 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1      ; quitte: 24 ↔ mc: 20, class rep: 24
       3 7 4 3 4 0 1 10 2 -1 -1 -1 -1 -1 -1 -1         ; quitte: 25 ↔ mc: 21, class rep: 25
       9 10 2 9 2 0 8 7 4 -1 -1 -1 -1 -1 -1 -1         ; quitte: 26 ↔ mc: 22, class rep: 25
       2 9 10 2 7 9 2 3 7 7 4 9 -1 -1 -1 -1            ; quitte: 27 ↔ mc: 23, class rep: 27
       3 1 10 3 10 11 7 4 8 -1 -1 -1 -1 -1 -1 -1       ; quitte: 28 ↔ mc: 28, class rep: 25
       1 10 11 1 11 4 1 4 0 7 4 11 -1 -1 -1 -1         ; quitte: 29 ↔ mc: 29, class rep: 29
       4 8 7 9 11 0 9 10 11 11 3 0 -1 -1 -1 -1         ; quitte: 30 ↔ mc: 30, class rep: 30
       4 11 7 4 9 11 9 10 11 -1 -1 -1 -1 -1 -1 -1      ; quitte: 31 ↔ mc: 31, class rep: 7
       9 4 5 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1    ; quitte: 32 ↔ mc: 32, class rep: 1
       9 4 5 0 3 8 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1       ; quitte: 33 ↔ mc: 33, class rep: 6
       0 4 5 1 0 5 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1       ; quitte: 34 ↔ mc: 34, class rep: 3
       8 4 5 8 5 3 3 5 1 -1 -1 -1 -1 -1 -1 -1          ; quitte: 35 ↔ mc: 35, class rep: 7
       9 4 5 2 11 3 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1      ; quitte: 36 ↔ mc: 40, class rep: 24
       0 2 11 0 11 8 4 5 9 -1 -1 -1 -1 -1 -1 -1        ; quitte: 37 ↔ mc: 41, class rep: 25
       0 4 5 0 5 1 2 11 3 -1 -1 -1 -1 -1 -1 -1         ; quitte: 38 ↔ mc: 42, class rep: 25
       2 5 1 2 8 5 2 11 8 4 5 8 -1 -1 -1 -1            ; quitte: 39 ↔ mc: 43, class rep: 29
       1 10 2 9 4 5 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1      ; quitte: 40 ↔ mc: 36, class rep: 6
       3 8 0 1 10 2 4 5 9 -1 -1 -1 -1 -1 -1 -1         ; quitte: 41 ↔ mc: 37, class rep: 22
       5 10 2 5 2 4 4 2 0 -1 -1 -1 -1 -1 -1 -1         ; quitte: 42 ↔ mc: 38, class rep: 7
       2 5 10 3 5 2 3 4 5 3 8 4 -1 -1 -1 -1            ; quitte: 43 ↔ mc: 39, class rep: 23
       10 11 3 10 3 1 9 4 5 -1 -1 -1 -1 -1 -1 -1       ; quitte: 44 ↔ mc: 44, class rep: 25
       4 5 9 0 1 8 8 1 10 8 10 11 -1 -1 -1 -1          ; quitte: 45 ↔ mc: 45, class rep: 30
       5 0 4 5 11 0 5 10 11 11 3 0 -1 -1 -1 -1         ; quitte: 46 ↔ mc: 46, class rep: 27
       5 8 4 5 10 8 10 11 8 -1 -1 -1 -1 -1 -1 -1       ; quitte: 47 ↔ mc: 47, class rep: 7
       9 8 7 5 9 7 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1       ; quitte: 48 ↔ mc: 48, class rep: 3
       9 0 3 9 3 5 5 3 7 -1 -1 -1 -1 -1 -1 -1          ; quitte: 49 ↔ mc: 49, class rep: 7
       0 8 7 0 7 1 1 7 5 -1 -1 -1 -1 -1 -1 -1          ; quitte: 50 ↔ mc: 50, class rep: 7
       1 3 5 3 7 5 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1       ; quitte: 51 ↔ mc: 51, class rep: 15
       7 5 9 7 9 8 3 2 11 -1 -1 -1 -1 -1 -1 -1         ; quitte: 52 ↔ mc: 56, class rep: 25
       9 7 5 9 2 7 9 0 2 2 11 7 -1 -1 -1 -1            ; quitte: 53 ↔ mc: 57, class rep: 27
       2 11 3 0 8 1 1 8 7 1 7 5 -1 -1 -1 -1            ; quitte: 54 ↔ mc: 58, class rep: 30
       11 1 2 11 7 1 7 5 1 -1 -1 -1 -1 -1 -1 -1        ; quitte: 55 ↔ mc: 59, class rep: 7
       9 8 7 9 7 5 10 2 1 -1 -1 -1 -1 -1 -1 -1         ; quitte: 56 ↔ mc: 52, class rep: 25
       10 2 1 9 0 5 5 0 3 5 3 7 -1 -1 -1 -1            ; quitte: 57 ↔ mc: 53, class rep: 30
       8 2 0 8 5 2 8 7 5 10 2 5 -1 -1 -1 -1            ; quitte: 58 ↔ mc: 54, class rep: 29
       2 5 10 2 3 5 3 7 5 -1 -1 -1 -1 -1 -1 -1         ; quitte: 59 ↔ mc: 55, class rep: 7
       9 8 5 8 7 5 10 3 1 10 11 3 -1 -1 -1 -1          ; quitte: 60 ↔ mc: 60, class rep: 60
       5 0 7 5 9 0 7 0 11 1 10 0 11 0 10 -1            ; quitte: 61 ↔ mc: 61, class rep: 25
       11 0 10 11 3 0 10 0 5 8 7 0 5 0 7 -1            ; quitte: 62 ↔ mc: 62, class rep: 25
       11 5 10 7 5 11 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1    ; quitte: 63 ↔ mc: 63, class rep: 3
       7 11 6 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1   ; quitte: 64 ↔ mc: 128, class rep: 1
       3 8 0 11 6 7 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1      ; quitte: 65 ↔ mc: 129, class rep: 6
       0 9 1 11 6 7 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1      ; quitte: 66 ↔ mc: 130, class rep: 24
       8 9 1 8 1 3 11 6 7 -1 -1 -1 -1 -1 -1 -1         ; quitte: 67 ↔ mc: 131, class rep: 25
       7 3 2 6 7 2 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1       ; quitte: 68 ↔ mc: 136, class rep: 3
       7 8 0 7 0 6 6 0 2 -1 -1 -1 -1 -1 -1 -1          ; quitte: 69 ↔ mc: 137, class rep: 7
       2 6 7 2 7 3 0 9 1 -1 -1 -1 -1 -1 -1 -1          ; quitte: 70 ↔ mc: 138, class rep: 25
       1 2 6 1 6 8 1 8 9 8 6 7 -1 -1 -1 -1             ; quitte: 71 ↔ mc: 139, class rep: 27
       10 2 1 6 7 11 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1     ; quitte: 72 ↔ mc: 132, class rep: 6
       1 10 2 3 8 0 6 7 11 -1 -1 -1 -1 -1 -1 -1        ; quitte: 73 ↔ mc: 133, class rep: 22
       2 0 9 2 9 10 6 7 11 -1 -1 -1 -1 -1 -1 -1        ; quitte: 74 ↔ mc: 134, class rep: 25
       6 7 11 2 3 10 10 3 8 10 8 9 -1 -1 -1 -1         ; quitte: 75 ↔ mc: 135, class rep: 30
       10 6 7 10 7 1 1 7 3 -1 -1 -1 -1 -1 -1 -1        ; quitte: 76 ↔ mc: 140, class rep: 7
       10 6 7 1 10 7 1 7 8 1 8 0 -1 -1 -1 -1           ; quitte: 77 ↔ mc: 141, class rep: 23
       0 7 3 0 10 7 0 9 10 6 7 10 -1 -1 -1 -1          ; quitte: 78 ↔ mc: 142, class rep: 29
       7 10 6 7 8 10 8 9 10 -1 -1 -1 -1 -1 -1 -1       ; quitte: 79 ↔ mc: 143, class rep: 7
       6 4 8 11 6 8 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1      ; quitte: 80 ↔ mc: 144, class rep: 3
       3 11 6 3 6 0 0 6 4 -1 -1 -1 -1 -1 -1 -1         ; quitte: 81 ↔ mc: 145, class rep: 7
       8 11 6 8 6 4 9 1 0 -1 -1 -1 -1 -1 -1 -1         ; quitte: 82 ↔ mc: 146, class rep: 25
       9 6 4 9 3 6 9 1 3 11 6 3 -1 -1 -1 -1            ; quitte: 83 ↔ mc: 147, class rep: 29
       8 3 2 8 2 4 4 2 6 -1 -1 -1 -1 -1 -1 -1          ; quitte: 84 ↔ mc: 152, class rep: 7
       0 2 4 4 2 6 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1       ; quitte: 85 ↔ mc: 153, class rep: 15
       1 0 9 2 4 3 2 6 4 4 8 3 -1 -1 -1 -1             ; quitte: 86 ↔ mc: 154, class rep: 30
       1 4 9 1 2 4 2 6 4 -1 -1 -1 -1 -1 -1 -1          ; quitte: 87 ↔ mc: 155, class rep: 7
       6 4 8 6 8 11 2 1 10 -1 -1 -1 -1 -1 -1 -1        ; quitte: 88 ↔ mc: 148, class rep: 25
       1 10 2 3 11 0 0 11 6 0 6 4 -1 -1 -1 -1          ; quitte: 89 ↔ mc: 149, class rep: 30
       4 8 11 4 11 6 0 9 2 2 9 10 -1 -1 -1 -1          ; quitte: 90 ↔ mc: 150, class rep: 60
       10 3 9 10 2 3 9 3 4 11 6 3 4 3 6 -1             ; quitte: 91 ↔ mc: 151, class rep: 25
       8 3 1 8 1 6 8 6 4 6 1 10 -1 -1 -1 -1            ; quitte: 92 ↔ mc: 156, class rep: 27
       10 0 1 10 6 0 6 4 0 -1 -1 -1 -1 -1 -1 -1        ; quitte: 93 ↔ mc: 157, class rep: 7
       4 3 6 4 8 3 6 3 10 0 9 3 10 3 9 -1              ; quitte: 94 ↔ mc: 158, class rep: 25
       10 4 9 6 4 10 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1     ; quitte: 95 ↔ mc: 159, class rep: 3
       4 5 9 7 11 6 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1      ; quitte: 96 ↔ mc: 160, class rep: 6
       0 3 8 4 5 9 11 6 7 -1 -1 -1 -1 -1 -1 -1         ; quitte: 97 ↔ mc: 161, class rep: 22
       5 1 0 5 0 4 7 11 6 -1 -1 -1 -1 -1 -1 -1         ; quitte: 98 ↔ mc: 162, class rep: 25
       11 6 7 8 4 3 3 4 5 3 5 1 -1 -1 -1 -1            ; quitte: 99 ↔ mc: 163, class rep: 30
       7 3 2 7 2 6 5 9 4 -1 -1 -1 -1 -1 -1 -1          ; quitte: 100 ↔ mc: 168, class rep: 25
       9 4 5 0 6 8 0 2 6 6 7 8 -1 -1 -1 -1             ; quitte: 101 ↔ mc: 169, class rep: 30
       3 2 6 3 6 7 1 0 5 5 0 4 -1 -1 -1 -1             ; quitte: 102 ↔ mc: 170, class rep: 60
       6 8 2 6 7 8 2 8 1 4 5 8 1 8 5 -1                ; quitte: 103 ↔ mc: 171, class rep: 25
       9 4 5 10 2 1 7 11 6 -1 -1 -1 -1 -1 -1 -1        ; quitte: 104 ↔ mc: 164, class rep: 22
       6 7 11 1 10 2 0 3 8 4 5 9 -1 -1 -1 -1           ; quitte: 105 ↔ mc: 165, class rep: 105
       7 11 6 5 10 4 4 10 2 4 2 0 -1 -1 -1 -1          ; quitte: 106 ↔ mc: 166, class rep: 30
       3 8 4 3 4 5 3 5 2 10 2 5 11 6 7 -1              ; quitte: 107 ↔ mc: 167, class rep: 22
       9 4 5 10 6 1 1 6 7 1 7 3 -1 -1 -1 -1            ; quitte: 108 ↔ mc: 172, class rep: 30
       1 10 6 1 6 7 1 7 0 8 0 7 9 4 5 -1               ; quitte: 109 ↔ mc: 173, class rep: 22
       4 10 0 4 5 10 0 10 3 6 7 10 3 10 7 -1           ; quitte: 110 ↔ mc: 174, class rep: 25
       7 10 6 7 8 10 5 10 4 4 10 8 -1 -1 -1 -1         ; quitte: 111 ↔ mc: 175, class rep: 6
       6 5 9 6 9 11 11 9 8 -1 -1 -1 -1 -1 -1 -1        ; quitte: 112 ↔ mc: 176, class rep: 7
       3 11 6 0 3 6 0 6 5 0 5 9 -1 -1 -1 -1            ; quitte: 113 ↔ mc: 177, class rep: 23
       0 8 11 0 11 5 0 5 1 5 11 6 -1 -1 -1 -1          ; quitte: 114 ↔ mc: 178, class rep: 27
       6 3 11 6 5 3 5 1 3 -1 -1 -1 -1 -1 -1 -1         ; quitte: 115 ↔ mc: 179, class rep: 7
       5 9 8 5 8 2 5 2 6 3 2 8 -1 -1 -1 -1             ; quitte: 116 ↔ mc: 184, class rep: 29
       9 6 5 9 0 6 0 2 6 -1 -1 -1 -1 -1 -1 -1          ; quitte: 117 ↔ mc: 185, class rep: 7
       1 8 5 1 0 8 5 8 6 3 2 8 6 8 2 -1                ; quitte: 118 ↔ mc: 186, class rep: 25
       1 6 5 2 6 1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1       ; quitte: 119 ↔ mc: 187, class rep: 3
       1 10 2 9 11 5 9 8 11 11 6 5 -1 -1 -1 -1         ; quitte: 120 ↔ mc: 180, class rep: 30
       0 3 11 0 11 6 0 6 9 5 9 6 1 10 2 -1             ; quitte: 121 ↔ mc: 181, class rep: 22
       11 5 8 11 6 5 8 5 0 10 2 5 0 5 2 -1             ; quitte: 122 ↔ mc: 182, class rep: 25
       6 3 11 6 5 3 2 3 10 10 3 5 -1 -1 -1 -1          ; quitte: 123 ↔ mc: 183, class rep: 6
       1 6 3 1 10 6 3 6 8 5 9 6 8 6 9 -1               ; quitte: 124 ↔ mc: 188, class rep: 25
       10 0 1 10 6 0 9 0 5 5 0 6 -1 -1 -1 -1           ; quitte: 125 ↔ mc: 189, class rep: 6
       0 8 3 5 10 6 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1      ; quitte: 126 ↔ mc: 190, class rep: 24
       10 6 5 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1   ; quitte: 127 ↔ mc: 191, class rep: 1
       10 5 6 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1   ; quitte: 128 ↔ mc: 64, class rep: 1
       0 3 8 5 6 10 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1      ; quitte: 129 ↔ mc: 65, class rep: 24
       9 1 0 5 6 10 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1      ; quitte: 130 ↔ mc: 66, class rep: 6
       1 3 8 1 8 9 5 6 10 -1 -1 -1 -1 -1 -1 -1         ; quitte: 131 ↔ mc: 67, class rep: 25
       2 11 3 10 5 6 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1     ; quitte: 132 ↔ mc: 72, class rep: 6
       11 8 0 11 0 2 10 5 6 -1 -1 -1 -1 -1 -1 -1       ; quitte: 133 ↔ mc: 73, class rep: 25
       0 9 1 2 11 3 5 6 10 -1 -1 -1 -1 -1 -1 -1        ; quitte: 134 ↔ mc: 74, class rep: 22
       5 6 10 1 2 9 9 2 11 9 11 8 -1 -1 -1 -1          ; quitte: 135 ↔ mc: 75, class rep: 30
       1 5 6 2 1 6 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1       ; quitte: 136 ↔ mc: 68, class rep: 3
       1 5 6 1 6 2 3 8 0 -1 -1 -1 -1 -1 -1 -1          ; quitte: 137 ↔ mc: 69, class rep: 25
       9 5 6 9 6 0 0 6 2 -1 -1 -1 -1 -1 -1 -1          ; quitte: 138 ↔ mc: 70, class rep: 7
       5 8 9 5 2 8 5 6 2 3 8 2 -1 -1 -1 -1             ; quitte: 139 ↔ mc: 71, class rep: 29
       6 11 3 6 3 5 5 3 1 -1 -1 -1 -1 -1 -1 -1         ; quitte: 140 ↔ mc: 76, class rep: 7
       0 11 8 0 5 11 0 1 5 5 6 11 -1 -1 -1 -1          ; quitte: 141 ↔ mc: 77, class rep: 27
       3 6 11 0 6 3 0 5 6 0 9 5 -1 -1 -1 -1            ; quitte: 142 ↔ mc: 78, class rep: 23
       6 9 5 6 11 9 11 8 9 -1 -1 -1 -1 -1 -1 -1        ; quitte: 143 ↔ mc: 79, class rep: 7
       5 6 10 4 8 7 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1      ; quitte: 144 ↔ mc: 80, class rep: 6
       4 0 3 4 3 7 6 10 5 -1 -1 -1 -1 -1 -1 -1         ; quitte: 145 ↔ mc: 81, class rep: 25
       1 0 9 5 6 10 8 7 4 -1 -1 -1 -1 -1 -1 -1         ; quitte: 146 ↔ mc: 82, class rep: 22
       10 5 6 1 7 9 1 3 7 7 4 9 -1 -1 -1 -1            ; quitte: 147 ↔ mc: 83, class rep: 30
       3 2 11 7 4 8 10 5 6 -1 -1 -1 -1 -1 -1 -1        ; quitte: 148 ↔ mc: 88, class rep: 22
       5 6 10 4 2 7 4 0 2 2 11 7 -1 -1 -1 -1           ; quitte: 149 ↔ mc: 89, class rep: 30
       0 9 1 4 8 7 2 11 3 5 6 10 -1 -1 -1 -1           ; quitte: 150 ↔ mc: 90, class rep: 105
       9 1 2 9 2 11 9 11 4 7 4 11 5 6 10 -1            ; quitte: 151 ↔ mc: 91, class rep: 22
       6 2 1 6 1 5 4 8 7 -1 -1 -1 -1 -1 -1 -1          ; quitte: 152 ↔ mc: 84, class rep: 25
       1 5 2 5 6 2 3 4 0 3 7 4 -1 -1 -1 -1             ; quitte: 153 ↔ mc: 85, class rep: 60
       8 7 4 9 5 0 0 5 6 0 6 2 -1 -1 -1 -1             ; quitte: 154 ↔ mc: 86, class rep: 30
       7 9 3 7 4 9 3 9 2 5 6 9 2 9 6 -1                ; quitte: 155 ↔ mc: 87, class rep: 25
       8 7 4 3 5 11 3 1 5 5 6 11 -1 -1 -1 -1           ; quitte: 156 ↔ mc: 92, class rep: 30
       5 11 1 5 6 11 1 11 0 7 4 11 0 11 4 -1           ; quitte: 157 ↔ mc: 93, class rep: 25
       0 9 5 0 5 6 0 6 3 11 3 6 8 7 4 -1               ; quitte: 158 ↔ mc: 94, class rep: 22
       6 9 5 6 11 9 4 9 7 7 9 11 -1 -1 -1 -1           ; quitte: 159 ↔ mc: 95, class rep: 6
       10 9 4 6 10 4 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1     ; quitte: 160 ↔ mc: 96, class rep: 3
       4 6 10 4 10 9 0 3 8 -1 -1 -1 -1 -1 -1 -1        ; quitte: 161 ↔ mc: 97, class rep: 25
       10 1 0 10 0 6 6 0 4 -1 -1 -1 -1 -1 -1 -1        ; quitte: 162 ↔ mc: 98, class rep: 7
       8 1 3 8 6 1 8 4 6 6 10 1 -1 -1 -1 -1            ; quitte: 163 ↔ mc: 99, class rep: 27
       10 9 4 10 4 6 11 3 2 -1 -1 -1 -1 -1 -1 -1       ; quitte: 164 ↔ mc: 104, class rep: 25
       0 2 8 2 11 8 4 10 9 4 6 10 -1 -1 -1 -1          ; quitte: 165 ↔ mc: 105, class rep: 60
       3 2 11 0 6 1 0 4 6 6 10 1 -1 -1 -1 -1           ; quitte: 166 ↔ mc: 106, class rep: 30
       6 1 4 6 10 1 4 1 8 2 11 1 8 1 11 -1             ; quitte: 167 ↔ mc: 107, class rep: 25
       1 9 4 1 4 2 2 4 6 -1 -1 -1 -1 -1 -1 -1          ; quitte: 168 ↔ mc: 100, class rep: 7
       3 8 0 1 9 2 2 9 4 2 4 6 -1 -1 -1 -1             ; quitte: 169 ↔ mc: 101, class rep: 30
       0 4 2 4 6 2 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1       ; quitte: 170 ↔ mc: 102, class rep: 15
       8 2 3 8 4 2 4 6 2 -1 -1 -1 -1 -1 -1 -1          ; quitte: 171 ↔ mc: 103, class rep: 7
       9 4 6 9 6 3 9 3 1 11 3 6 -1 -1 -1 -1            ; quitte: 172 ↔ mc: 108, class rep: 29
       8 1 11 8 0 1 11 1 6 9 4 1 6 1 4 -1              ; quitte: 173 ↔ mc: 109, class rep: 25
       3 6 11 3 0 6 0 4 6 -1 -1 -1 -1 -1 -1 -1         ; quitte: 174 ↔ mc: 110, class rep: 7
       6 8 4 11 8 6 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1      ; quitte: 175 ↔ mc: 111, class rep: 3
       7 6 10 7 10 8 8 10 9 -1 -1 -1 -1 -1 -1 -1       ; quitte: 176 ↔ mc: 112, class rep: 7
       0 3 7 0 7 10 0 10 9 6 10 7 -1 -1 -1 -1          ; quitte: 177 ↔ mc: 113, class rep: 29
       10 7 6 1 7 10 1 8 7 1 0 8 -1 -1 -1 -1           ; quitte: 178 ↔ mc: 114, class rep: 23
       10 7 6 10 1 7 1 3 7 -1 -1 -1 -1 -1 -1 -1        ; quitte: 179 ↔ mc: 115, class rep: 7
       2 11 3 10 8 6 10 9 8 8 7 6 -1 -1 -1 -1          ; quitte: 180 ↔ mc: 120, class rep: 30
       2 7 0 2 11 7 0 7 9 6 10 7 9 7 10 -1             ; quitte: 181 ↔ mc: 121, class rep: 25
       1 0 8 1 8 7 1 7 10 6 10 7 2 11 3 -1             ; quitte: 182 ↔ mc: 122, class rep: 22
       11 1 2 11 7 1 10 1 6 6 1 7 -1 -1 -1 -1          ; quitte: 183 ↔ mc: 123, class rep: 6
       1 6 2 1 8 6 1 9 8 8 7 6 -1 -1 -1 -1             ; quitte: 184 ↔ mc: 116, class rep: 27
       2 9 6 2 1 9 6 9 7 0 3 9 7 9 3 -1                ; quitte: 185 ↔ mc: 117, class rep: 25
       7 0 8 7 6 0 6 2 0 -1 -1 -1 -1 -1 -1 -1          ; quitte: 186 ↔ mc: 118, class rep: 7
       7 2 3 6 2 7 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1       ; quitte: 187 ↔ mc: 119, class rep: 3
       8 6 9 8 7 6 9 6 1 11 3 6 1 6 3 -1               ; quitte: 188 ↔ mc: 124, class rep: 25
       0 1 9 11 7 6 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1      ; quitte: 189 ↔ mc: 125, class rep: 24
       7 0 8 7 6 0 3 0 11 11 0 6 -1 -1 -1 -1           ; quitte: 190 ↔ mc: 126, class rep: 6
       7 6 11 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1   ; quitte: 191 ↔ mc: 127, class rep: 1
       11 10 5 7 11 5 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1    ; quitte: 192 ↔ mc: 192, class rep: 3
       11 10 5 11 5 7 8 0 3 -1 -1 -1 -1 -1 -1 -1       ; quitte: 193 ↔ mc: 193, class rep: 25
       5 7 11 5 11 10 1 0 9 -1 -1 -1 -1 -1 -1 -1       ; quitte: 194 ↔ mc: 194, class rep: 25
       10 5 7 10 7 11 9 1 8 8 1 3 -1 -1 -1 -1          ; quitte: 195 ↔ mc: 195, class rep: 60
       2 10 5 2 5 3 3 5 7 -1 -1 -1 -1 -1 -1 -1         ; quitte: 196 ↔ mc: 200, class rep: 7
       8 0 2 8 2 5 8 5 7 10 5 2 -1 -1 -1 -1            ; quitte: 197 ↔ mc: 201, class rep: 29
       9 1 0 5 3 10 5 7 3 3 2 10 -1 -1 -1 -1           ; quitte: 198 ↔ mc: 202, class rep: 30
       9 2 8 9 1 2 8 2 7 10 5 2 7 2 5 -1               ; quitte: 199 ↔ mc: 203, class rep: 25
       11 2 1 11 1 7 7 1 5 -1 -1 -1 -1 -1 -1 -1        ; quitte: 200 ↔ mc: 196, class rep: 7
       0 3 8 1 7 2 1 5 7 7 11 2 -1 -1 -1 -1            ; quitte: 201 ↔ mc: 197, class rep: 30
       9 5 7 9 7 2 9 2 0 2 7 11 -1 -1 -1 -1            ; quitte: 202 ↔ mc: 198, class rep: 27
       7 2 5 7 11 2 5 2 9 3 8 2 9 2 8 -1               ; quitte: 203 ↔ mc: 199, class rep: 25
       1 5 3 3 5 7 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1       ; quitte: 204 ↔ mc: 204, class rep: 15
       0 7 8 0 1 7 1 5 7 -1 -1 -1 -1 -1 -1 -1          ; quitte: 205 ↔ mc: 205, class rep: 7
       9 3 0 9 5 3 5 7 3 -1 -1 -1 -1 -1 -1 -1          ; quitte: 206 ↔ mc: 206, class rep: 7
       9 7 8 5 7 9 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1       ; quitte: 207 ↔ mc: 207, class rep: 3
       5 4 8 5 8 10 10 8 11 -1 -1 -1 -1 -1 -1 -1       ; quitte: 208 ↔ mc: 208, class rep: 7
       5 4 0 5 0 11 5 11 10 11 0 3 -1 -1 -1 -1         ; quitte: 209 ↔ mc: 209, class rep: 27
       0 9 1 8 10 4 8 11 10 10 5 4 -1 -1 -1 -1         ; quitte: 210 ↔ mc: 210, class rep: 30
       10 4 11 10 5 4 11 4 3 9 1 4 3 4 1 -1            ; quitte: 211 ↔ mc: 211, class rep: 25
       2 10 5 3 2 5 3 5 4 3 4 8 -1 -1 -1 -1            ; quitte: 212 ↔ mc: 216, class rep: 23
       5 2 10 5 4 2 4 0 2 -1 -1 -1 -1 -1 -1 -1         ; quitte: 213 ↔ mc: 217, class rep: 7
       3 2 10 3 10 5 3 5 8 4 8 5 0 9 1 -1              ; quitte: 214 ↔ mc: 218, class rep: 22
       5 2 10 5 4 2 1 2 9 9 2 4 -1 -1 -1 -1            ; quitte: 215 ↔ mc: 219, class rep: 6
       2 1 5 2 5 8 2 8 11 4 8 5 -1 -1 -1 -1            ; quitte: 216 ↔ mc: 212, class rep: 29
       0 11 4 0 3 11 4 11 5 2 1 11 5 11 1 -1           ; quitte: 217 ↔ mc: 213, class rep: 25
       0 5 2 0 9 5 2 5 11 4 8 5 11 5 8 -1              ; quitte: 218 ↔ mc: 214, class rep: 25
       9 5 4 2 3 11 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1      ; quitte: 219 ↔ mc: 215, class rep: 24
       8 5 4 8 3 5 3 1 5 -1 -1 -1 -1 -1 -1 -1          ; quitte: 220 ↔ mc: 220, class rep: 7
       0 5 4 1 5 0 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1       ; quitte: 221 ↔ mc: 221, class rep: 3
       8 5 4 8 3 5 9 5 0 0 5 3 -1 -1 -1 -1             ; quitte: 222 ↔ mc: 222, class rep: 6
       9 5 4 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1    ; quitte: 223 ↔ mc: 223, class rep: 1
       4 7 11 4 11 9 9 11 10 -1 -1 -1 -1 -1 -1 -1      ; quitte: 224 ↔ mc: 224, class rep: 7
       0 3 8 4 7 9 9 7 11 9 11 10 -1 -1 -1 -1          ; quitte: 225 ↔ mc: 225, class rep: 30
       1 11 10 1 4 11 1 0 4 7 11 4 -1 -1 -1 -1         ; quitte: 226 ↔ mc: 226, class rep: 29
       3 4 1 3 8 4 1 4 10 7 11 4 10 4 11 -1            ; quitte: 227 ↔ mc: 227, class rep: 25
       2 10 9 2 9 7 2 7 3 7 9 4 -1 -1 -1 -1            ; quitte: 228 ↔ mc: 232, class rep: 27
       9 7 10 9 4 7 10 7 2 8 0 7 2 7 0 -1              ; quitte: 229 ↔ mc: 233, class rep: 25
       3 10 7 3 2 10 7 10 4 1 0 10 4 10 0 -1           ; quitte: 230 ↔ mc: 234, class rep: 25
       1 2 10 8 4 7 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1      ; quitte: 231 ↔ mc: 235, class rep: 24
       4 7 11 9 4 11 9 11 2 9 2 1 -1 -1 -1 -1          ; quitte: 232 ↔ mc: 228, class rep: 23
       9 4 7 9 7 11 9 11 1 2 1 11 0 3 8 -1             ; quitte: 233 ↔ mc: 229, class rep: 22
       11 4 7 11 2 4 2 0 4 -1 -1 -1 -1 -1 -1 -1        ; quitte: 234 ↔ mc: 230, class rep: 7
       11 4 7 11 2 4 8 4 3 3 4 2 -1 -1 -1 -1           ; quitte: 235 ↔ mc: 231, class rep: 6
       4 1 9 4 7 1 7 3 1 -1 -1 -1 -1 -1 -1 -1          ; quitte: 236 ↔ mc: 236, class rep: 7
       4 1 9 4 7 1 0 1 8 8 1 7 -1 -1 -1 -1             ; quitte: 237 ↔ mc: 237, class rep: 6
       4 3 0 7 3 4 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1       ; quitte: 238 ↔ mc: 238, class rep: 3
       4 7 8 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1    ; quitte: 239 ↔ mc: 239, class rep: 1
       9 8 10 10 8 11 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1    ; quitte: 240 ↔ mc: 240, class rep: 15
       3 9 0 3 11 9 11 10 9 -1 -1 -1 -1 -1 -1 -1       ; quitte: 241 ↔ mc: 241, class rep: 7
       0 10 1 0 8 10 8 11 10 -1 -1 -1 -1 -1 -1 -1      ; quitte: 242 ↔ mc: 242, class rep: 7
       3 10 1 11 10 3 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1    ; quitte: 243 ↔ mc: 243, class rep: 3
       2 8 3 2 10 8 10 9 8 -1 -1 -1 -1 -1 -1 -1        ; quitte: 244 ↔ mc: 248, class rep: 7
       9 2 10 0 2 9 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1      ; quitte: 245 ↔ mc: 249, class rep: 3
       2 8 3 2 10 8 0 8 1 1 8 10 -1 -1 -1 -1           ; quitte: 246 ↔ mc: 250, class rep: 6
       1 2 10 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1   ; quitte: 247 ↔ mc: 251, class rep: 1
       1 11 2 1 9 11 9 8 11 -1 -1 -1 -1 -1 -1 -1       ; quitte: 248 ↔ mc: 244, class rep: 7
       3 9 0 3 11 9 1 9 2 2 9 11 -1 -1 -1 -1           ; quitte: 249 ↔ mc: 245, class rep: 6
       0 11 2 8 11 0 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1     ; quitte: 250 ↔ mc: 246, class rep: 3
       3 11 2 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1   ; quitte: 251 ↔ mc: 247, class rep: 1
       1 8 3 9 8 1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1       ; quitte: 252 ↔ mc: 252, class rep: 3
       0 1 9 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1    ; quitte: 253 ↔ mc: 253, class rep: 1
       0 8 3 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1    ; quitte: 254 ↔ mc: 254, class rep: 1
       -1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1 ; quitte: 255 ↔ mc: 255, class rep: 0
       ))
  :test 'equalp
  :documentation "Triangle cases.
Indexed by `(+ (* case 16) + triangle)`.")

(a:define-constant +mc-ambiguous-triangle-cases+
    (make-array
     256
     :element-type '(unsigned-byte 8)
     :initial-contents
     '(0                         ; quitte: 0 ↔ mc: 0, class rep: 0
       1                         ; quitte: 1 ↔ mc: 1, class rep: 1
       2                         ; quitte: 2 ↔ mc: 2, class rep: 1
       3                         ; quitte: 3 ↔ mc: 3, class rep: 3
       4                         ; quitte: 4 ↔ mc: 8, class rep: 1
       5                         ; quitte: 5 ↔ mc: 9, class rep: 3
       105                       ; quitte: 6 ↔ mc: 10, class rep: 6
       7                         ; quitte: 7 ↔ mc: 11, class rep: 7
       8                         ; quitte: 8 ↔ mc: 4, class rep: 1
       105                       ; quitte: 9 ↔ mc: 5, class rep: 6
       10                        ; quitte: 10 ↔ mc: 6, class rep: 3
       11                        ; quitte: 11 ↔ mc: 7, class rep: 7
       12                        ; quitte: 12 ↔ mc: 12, class rep: 3
       13                        ; quitte: 13 ↔ mc: 13, class rep: 7
       14                        ; quitte: 14 ↔ mc: 14, class rep: 7
       15                        ; quitte: 15 ↔ mc: 15, class rep: 15
       16                        ; quitte: 16 ↔ mc: 16, class rep: 1
       17                        ; quitte: 17 ↔ mc: 17, class rep: 3
       105                       ; quitte: 18 ↔ mc: 18, class rep: 6
       19                        ; quitte: 19 ↔ mc: 19, class rep: 7
       105                       ; quitte: 20 ↔ mc: 24, class rep: 6
       21                        ; quitte: 21 ↔ mc: 25, class rep: 7
       105                       ; quitte: 22 ↔ mc: 26, class rep: 22
       23                        ; quitte: 23 ↔ mc: 27, class rep: 23
       105                       ; quitte: 24 ↔ mc: 20, class rep: 24
       105                       ; quitte: 25 ↔ mc: 21, class rep: 25
       105                       ; quitte: 26 ↔ mc: 22, class rep: 25
       27                        ; quitte: 27 ↔ mc: 23, class rep: 27
       105                       ; quitte: 28 ↔ mc: 28, class rep: 25
       29                        ; quitte: 29 ↔ mc: 29, class rep: 29
       105                       ; quitte: 30 ↔ mc: 30, class rep: 30
       31                        ; quitte: 31 ↔ mc: 31, class rep: 7
       32                        ; quitte: 32 ↔ mc: 32, class rep: 1
       105                       ; quitte: 33 ↔ mc: 33, class rep: 6
       34                        ; quitte: 34 ↔ mc: 34, class rep: 3
       35                        ; quitte: 35 ↔ mc: 35, class rep: 7
       105                       ; quitte: 36 ↔ mc: 40, class rep: 24
       105                       ; quitte: 37 ↔ mc: 41, class rep: 25
       105                       ; quitte: 38 ↔ mc: 42, class rep: 25
       39                        ; quitte: 39 ↔ mc: 43, class rep: 29
       105                       ; quitte: 40 ↔ mc: 36, class rep: 6
       105                       ; quitte: 41 ↔ mc: 37, class rep: 22
       42                        ; quitte: 42 ↔ mc: 38, class rep: 7
       43                        ; quitte: 43 ↔ mc: 39, class rep: 23
       105                       ; quitte: 44 ↔ mc: 44, class rep: 25
       105                       ; quitte: 45 ↔ mc: 45, class rep: 30
       46                        ; quitte: 46 ↔ mc: 46, class rep: 27
       47                        ; quitte: 47 ↔ mc: 47, class rep: 7
       48                        ; quitte: 48 ↔ mc: 48, class rep: 3
       49                        ; quitte: 49 ↔ mc: 49, class rep: 7
       50                        ; quitte: 50 ↔ mc: 50, class rep: 7
       51                        ; quitte: 51 ↔ mc: 51, class rep: 15
       105                       ; quitte: 52 ↔ mc: 56, class rep: 25
       53                        ; quitte: 53 ↔ mc: 57, class rep: 27
       105                       ; quitte: 54 ↔ mc: 58, class rep: 30
       55                        ; quitte: 55 ↔ mc: 59, class rep: 7
       105                       ; quitte: 56 ↔ mc: 52, class rep: 25
       105                       ; quitte: 57 ↔ mc: 53, class rep: 30
       58                        ; quitte: 58 ↔ mc: 54, class rep: 29
       59                        ; quitte: 59 ↔ mc: 55, class rep: 7
       105                       ; quitte: 60 ↔ mc: 60, class rep: 60
       105                       ; quitte: 61 ↔ mc: 61, class rep: 25
       105                       ; quitte: 62 ↔ mc: 62, class rep: 25
       63                        ; quitte: 63 ↔ mc: 63, class rep: 3
       64                        ; quitte: 64 ↔ mc: 128, class rep: 1
       105                       ; quitte: 65 ↔ mc: 129, class rep: 6
       105                       ; quitte: 66 ↔ mc: 130, class rep: 24
       105                       ; quitte: 67 ↔ mc: 131, class rep: 25
       68                        ; quitte: 68 ↔ mc: 136, class rep: 3
       69                        ; quitte: 69 ↔ mc: 137, class rep: 7
       105                       ; quitte: 70 ↔ mc: 138, class rep: 25
       71                        ; quitte: 71 ↔ mc: 139, class rep: 27
       105                       ; quitte: 72 ↔ mc: 132, class rep: 6
       105                       ; quitte: 73 ↔ mc: 133, class rep: 22
       105                       ; quitte: 74 ↔ mc: 134, class rep: 25
       105                       ; quitte: 75 ↔ mc: 135, class rep: 30
       76                        ; quitte: 76 ↔ mc: 140, class rep: 7
       77                        ; quitte: 77 ↔ mc: 141, class rep: 23
       78                        ; quitte: 78 ↔ mc: 142, class rep: 29
       79                        ; quitte: 79 ↔ mc: 143, class rep: 7
       80                        ; quitte: 80 ↔ mc: 144, class rep: 3
       81                        ; quitte: 81 ↔ mc: 145, class rep: 7
       105                       ; quitte: 82 ↔ mc: 146, class rep: 25
       83                        ; quitte: 83 ↔ mc: 147, class rep: 29
       84                        ; quitte: 84 ↔ mc: 152, class rep: 7
       85                        ; quitte: 85 ↔ mc: 153, class rep: 15
       105                       ; quitte: 86 ↔ mc: 154, class rep: 30
       87                        ; quitte: 87 ↔ mc: 155, class rep: 7
       105                       ; quitte: 88 ↔ mc: 148, class rep: 25
       105                       ; quitte: 89 ↔ mc: 149, class rep: 30
       105                       ; quitte: 90 ↔ mc: 150, class rep: 60
       105                       ; quitte: 91 ↔ mc: 151, class rep: 25
       92                        ; quitte: 92 ↔ mc: 156, class rep: 27
       93                        ; quitte: 93 ↔ mc: 157, class rep: 7
       105                       ; quitte: 94 ↔ mc: 158, class rep: 25
       95                        ; quitte: 95 ↔ mc: 159, class rep: 3
       105                       ; quitte: 96 ↔ mc: 160, class rep: 6
       105                       ; quitte: 97 ↔ mc: 161, class rep: 22
       105                       ; quitte: 98 ↔ mc: 162, class rep: 25
       105                       ; quitte: 99 ↔ mc: 163, class rep: 30
       105                       ; quitte: 100 ↔ mc: 168, class rep: 25
       105                       ; quitte: 101 ↔ mc: 169, class rep: 30
       105                       ; quitte: 102 ↔ mc: 170, class rep: 60
       105                       ; quitte: 103 ↔ mc: 171, class rep: 25
       105                       ; quitte: 104 ↔ mc: 164, class rep: 22
       105                       ; quitte: 105 ↔ mc: 165, class rep: 105
       105                       ; quitte: 106 ↔ mc: 166, class rep: 30
       105                       ; quitte: 107 ↔ mc: 167, class rep: 22
       105                       ; quitte: 108 ↔ mc: 172, class rep: 30
       105                       ; quitte: 109 ↔ mc: 173, class rep: 22
       105                       ; quitte: 110 ↔ mc: 174, class rep: 25
       105                       ; quitte: 111 ↔ mc: 175, class rep: 6
       112                       ; quitte: 112 ↔ mc: 176, class rep: 7
       113                       ; quitte: 113 ↔ mc: 177, class rep: 23
       114                       ; quitte: 114 ↔ mc: 178, class rep: 27
       115                       ; quitte: 115 ↔ mc: 179, class rep: 7
       116                       ; quitte: 116 ↔ mc: 184, class rep: 29
       117                       ; quitte: 117 ↔ mc: 185, class rep: 7
       105                       ; quitte: 118 ↔ mc: 186, class rep: 25
       119                       ; quitte: 119 ↔ mc: 187, class rep: 3
       105                       ; quitte: 120 ↔ mc: 180, class rep: 30
       105                       ; quitte: 121 ↔ mc: 181, class rep: 22
       105                       ; quitte: 122 ↔ mc: 182, class rep: 25
       105                       ; quitte: 123 ↔ mc: 183, class rep: 6
       105                       ; quitte: 124 ↔ mc: 188, class rep: 25
       105                       ; quitte: 125 ↔ mc: 189, class rep: 6
       105                       ; quitte: 126 ↔ mc: 190, class rep: 24
       127                       ; quitte: 127 ↔ mc: 191, class rep: 1
       128                       ; quitte: 128 ↔ mc: 64, class rep: 1
       105                       ; quitte: 129 ↔ mc: 65, class rep: 24
       105                       ; quitte: 130 ↔ mc: 66, class rep: 6
       105                       ; quitte: 131 ↔ mc: 67, class rep: 25
       105                       ; quitte: 132 ↔ mc: 72, class rep: 6
       105                       ; quitte: 133 ↔ mc: 73, class rep: 25
       105                       ; quitte: 134 ↔ mc: 74, class rep: 22
       105                       ; quitte: 135 ↔ mc: 75, class rep: 30
       136                       ; quitte: 136 ↔ mc: 68, class rep: 3
       105                       ; quitte: 137 ↔ mc: 69, class rep: 25
       138                       ; quitte: 138 ↔ mc: 70, class rep: 7
       139                       ; quitte: 139 ↔ mc: 71, class rep: 29
       140                       ; quitte: 140 ↔ mc: 76, class rep: 7
       141                       ; quitte: 141 ↔ mc: 77, class rep: 27
       142                       ; quitte: 142 ↔ mc: 78, class rep: 23
       143                       ; quitte: 143 ↔ mc: 79, class rep: 7
       105                       ; quitte: 144 ↔ mc: 80, class rep: 6
       105                       ; quitte: 145 ↔ mc: 81, class rep: 25
       105                       ; quitte: 146 ↔ mc: 82, class rep: 22
       105                       ; quitte: 147 ↔ mc: 83, class rep: 30
       105                       ; quitte: 148 ↔ mc: 88, class rep: 22
       105                       ; quitte: 149 ↔ mc: 89, class rep: 30
       105                       ; quitte: 150 ↔ mc: 90, class rep: 105
       105                       ; quitte: 151 ↔ mc: 91, class rep: 22
       105                       ; quitte: 152 ↔ mc: 84, class rep: 25
       105                       ; quitte: 153 ↔ mc: 85, class rep: 60
       105                       ; quitte: 154 ↔ mc: 86, class rep: 30
       105                       ; quitte: 155 ↔ mc: 87, class rep: 25
       105                       ; quitte: 156 ↔ mc: 92, class rep: 30
       105                       ; quitte: 157 ↔ mc: 93, class rep: 25
       105                       ; quitte: 158 ↔ mc: 94, class rep: 22
       105                       ; quitte: 159 ↔ mc: 95, class rep: 6
       160                       ; quitte: 160 ↔ mc: 96, class rep: 3
       105                       ; quitte: 161 ↔ mc: 97, class rep: 25
       162                       ; quitte: 162 ↔ mc: 98, class rep: 7
       163                       ; quitte: 163 ↔ mc: 99, class rep: 27
       105                       ; quitte: 164 ↔ mc: 104, class rep: 25
       105                       ; quitte: 165 ↔ mc: 105, class rep: 60
       105                       ; quitte: 166 ↔ mc: 106, class rep: 30
       105                       ; quitte: 167 ↔ mc: 107, class rep: 25
       168                       ; quitte: 168 ↔ mc: 100, class rep: 7
       105                       ; quitte: 169 ↔ mc: 101, class rep: 30
       170                       ; quitte: 170 ↔ mc: 102, class rep: 15
       171                       ; quitte: 171 ↔ mc: 103, class rep: 7
       172                       ; quitte: 172 ↔ mc: 108, class rep: 29
       105                       ; quitte: 173 ↔ mc: 109, class rep: 25
       174                       ; quitte: 174 ↔ mc: 110, class rep: 7
       175                       ; quitte: 175 ↔ mc: 111, class rep: 3
       176                       ; quitte: 176 ↔ mc: 112, class rep: 7
       177                       ; quitte: 177 ↔ mc: 113, class rep: 29
       178                       ; quitte: 178 ↔ mc: 114, class rep: 23
       179                       ; quitte: 179 ↔ mc: 115, class rep: 7
       105                       ; quitte: 180 ↔ mc: 120, class rep: 30
       105                       ; quitte: 181 ↔ mc: 121, class rep: 25
       105                       ; quitte: 182 ↔ mc: 122, class rep: 22
       105                       ; quitte: 183 ↔ mc: 123, class rep: 6
       184                       ; quitte: 184 ↔ mc: 116, class rep: 27
       105                       ; quitte: 185 ↔ mc: 117, class rep: 25
       186                       ; quitte: 186 ↔ mc: 118, class rep: 7
       187                       ; quitte: 187 ↔ mc: 119, class rep: 3
       105                       ; quitte: 188 ↔ mc: 124, class rep: 25
       105                       ; quitte: 189 ↔ mc: 125, class rep: 24
       105                       ; quitte: 190 ↔ mc: 126, class rep: 6
       191                       ; quitte: 191 ↔ mc: 127, class rep: 1
       192                       ; quitte: 192 ↔ mc: 192, class rep: 3
       105                       ; quitte: 193 ↔ mc: 193, class rep: 25
       105                       ; quitte: 194 ↔ mc: 194, class rep: 25
       105                       ; quitte: 195 ↔ mc: 195, class rep: 60
       196                       ; quitte: 196 ↔ mc: 200, class rep: 7
       197                       ; quitte: 197 ↔ mc: 201, class rep: 29
       105                       ; quitte: 198 ↔ mc: 202, class rep: 30
       105                       ; quitte: 199 ↔ mc: 203, class rep: 25
       200                       ; quitte: 200 ↔ mc: 196, class rep: 7
       105                       ; quitte: 201 ↔ mc: 197, class rep: 30
       202                       ; quitte: 202 ↔ mc: 198, class rep: 27
       105                       ; quitte: 203 ↔ mc: 199, class rep: 25
       204                       ; quitte: 204 ↔ mc: 204, class rep: 15
       205                       ; quitte: 205 ↔ mc: 205, class rep: 7
       206                       ; quitte: 206 ↔ mc: 206, class rep: 7
       207                       ; quitte: 207 ↔ mc: 207, class rep: 3
       208                       ; quitte: 208 ↔ mc: 208, class rep: 7
       209                       ; quitte: 209 ↔ mc: 209, class rep: 27
       105                       ; quitte: 210 ↔ mc: 210, class rep: 30
       105                       ; quitte: 211 ↔ mc: 211, class rep: 25
       212                       ; quitte: 212 ↔ mc: 216, class rep: 23
       213                       ; quitte: 213 ↔ mc: 217, class rep: 7
       105                       ; quitte: 214 ↔ mc: 218, class rep: 22
       105                       ; quitte: 215 ↔ mc: 219, class rep: 6
       216                       ; quitte: 216 ↔ mc: 212, class rep: 29
       105                       ; quitte: 217 ↔ mc: 213, class rep: 25
       105                       ; quitte: 218 ↔ mc: 214, class rep: 25
       105                       ; quitte: 219 ↔ mc: 215, class rep: 24
       220                       ; quitte: 220 ↔ mc: 220, class rep: 7
       221                       ; quitte: 221 ↔ mc: 221, class rep: 3
       105                       ; quitte: 222 ↔ mc: 222, class rep: 6
       223                       ; quitte: 223 ↔ mc: 223, class rep: 1
       224                       ; quitte: 224 ↔ mc: 224, class rep: 7
       105                       ; quitte: 225 ↔ mc: 225, class rep: 30
       226                       ; quitte: 226 ↔ mc: 226, class rep: 29
       105                       ; quitte: 227 ↔ mc: 227, class rep: 25
       228                       ; quitte: 228 ↔ mc: 232, class rep: 27
       105                       ; quitte: 229 ↔ mc: 233, class rep: 25
       105                       ; quitte: 230 ↔ mc: 234, class rep: 25
       105                       ; quitte: 231 ↔ mc: 235, class rep: 24
       232                       ; quitte: 232 ↔ mc: 228, class rep: 23
       105                       ; quitte: 233 ↔ mc: 229, class rep: 22
       234                       ; quitte: 234 ↔ mc: 230, class rep: 7
       105                       ; quitte: 235 ↔ mc: 231, class rep: 6
       236                       ; quitte: 236 ↔ mc: 236, class rep: 7
       105                       ; quitte: 237 ↔ mc: 237, class rep: 6
       238                       ; quitte: 238 ↔ mc: 238, class rep: 3
       239                       ; quitte: 239 ↔ mc: 239, class rep: 1
       240                       ; quitte: 240 ↔ mc: 240, class rep: 15
       241                       ; quitte: 241 ↔ mc: 241, class rep: 7
       242                       ; quitte: 242 ↔ mc: 242, class rep: 7
       243                       ; quitte: 243 ↔ mc: 243, class rep: 3
       244                       ; quitte: 244 ↔ mc: 248, class rep: 7
       245                       ; quitte: 245 ↔ mc: 249, class rep: 3
       105                       ; quitte: 246 ↔ mc: 250, class rep: 6
       247                       ; quitte: 247 ↔ mc: 251, class rep: 1
       248                       ; quitte: 248 ↔ mc: 244, class rep: 7
       105                       ; quitte: 249 ↔ mc: 245, class rep: 6
       250                       ; quitte: 250 ↔ mc: 246, class rep: 3
       251                       ; quitte: 251 ↔ mc: 247, class rep: 1
       252                       ; quitte: 252 ↔ mc: 252, class rep: 3
       253                       ; quitte: 253 ↔ mc: 253, class rep: 1
       254                       ; quitte: 254 ↔ mc: 254, class rep: 1
       255                       ; quitte: 255 ↔ mc: 255, class rep: 0
       ))
  :test 'equalp
  :documentation "Ambiguous triangle cases.")

;;; TODO: trilerp for trilinear interpolation?
;;;
;;; TODO: If I put TMC in a separate package, I could just provide a
;;; function called make-uniform-mesh which creates an intermediate
;;; struct that should not be used by others.
;;; Or could just call it make-uniform-grid or whatever.
;;; So that I can choose whatever representation I want and be able to
;;; change it later.
;;; But I would need to export the type if someone wanted to keep it
;;; around for later or declare the type.

#+(or)
;; TODO: Should return the normals I guess.
;; Or maybe add the :compute-normals parameter.
(serdes:serialize
 (time
  (contour (mesh:make-uniform-mesh #(0 0 0 1 1 1) :dimensions #(40 40 40))
           #'cesogen/fields:gyroid))
 #P"/tmp/out.ply")

#+(or)
(uiop:with-output-file (*standard-output* #P"/home/paul/polymtl/external/tmc/mc/cesogen.log"
                                          :if-exists :supersede)
  (let ((mesh (ignore-errors
               (contour (mesh:make-uniform-mesh #(-1 -1 -1 1 1 1) :spacing #(0.03 0.03 0.03))
                        (cesogen:generate-sdf
                         '("box" "gyroid" "scale" "0.49751243,0.49751243,0.49751243" "dilate" "0.55"))))))
    (cond ((null mesh)
           (format t "failed to generate~%"))
          (t (serdes:serialize mesh #P"/tmp/out.ply")))))

#+(or)                                  ;TODO: This succeeds, but compare results with different isovalues and with original TMC.
(uiop:with-input-file (in #P"/home/paul/polymtl/external/tmc/mc/skull128.bin" :element-type '(unsigned-byte 8))
  (let* ((nc (nibbles:read-ub16/le in))
         (nr (nibbles:read-ub16/le in))
         (ns (nibbles:read-ub16/le in))
         (sc (nibbles:read-ieee-single/le in))
         (sr (nibbles:read-ieee-single/le in))
         (ss (nibbles:read-ieee-single/le in))
         (field (nibbles:read-ub16/le-sequence 'vector in (* nc nr ns))))
    (setf field (map '(vector double-float) (lambda (x) (coerce x 'double-float)) field))
    (uiop:with-output-file (*standard-output* #P"/home/paul/polymtl/external/tmc/mc/cesogen.log"
                                              :if-exists :supersede)
      (multiple-value-bind (points cells)
          (ignore-errors
           (polygonize/tmc
            field
            (mesh:make-uniform-mesh (vector 0 0 0) :dimensions (vector nc nr ns)
                                                   :spacing (vector sc sr ss))
            801.3d0))
        (cond ((or (null points) (null cells))
               (format *error-output* "failed to generate~%"))
              (t (serdes:serialize (mesh:make-triangle-mesh points cells) #P"/tmp/skull.ply")))))))

#+(or)
;;; FIXME crashes, but because of overflow.
;;; So it's because of how I put infinity on the edges.
;;; I'm not sure this is fixable; I should probably not put infinity,
;;; but what can I put?
;;; 10 or 100 times the max value in the field?
;;; That might be safer.
;;; I could probably ask Bruno.
;;; Actually, yeah, whatever would give a huge gradient, without being
;;; infinity.
;;; It's just supposed to look flat.
;;;
;;; Actually even with something like 10e9 times, it would still be
;;; fine.
;;; Because the actual max is 10e308.
;;; However, this indicates a flaw in my contour function.
;;; How do others do to contour a box??
;;; Or should I just intersect the box in a bigger field?
(uiop:with-input-file (in #P"/home/paul/polymtl/external/tmc/mc/skull128.bin" :element-type '(unsigned-byte 8))
  (let* ((nc (nibbles:read-ub16/le in))
         (nr (nibbles:read-ub16/le in))
         (ns (nibbles:read-ub16/le in))
         (sc (nibbles:read-ieee-single/le in))
         (sr (nibbles:read-ieee-single/le in))
         (ss (nibbles:read-ieee-single/le in))
         (field (nibbles:read-ub16/le-sequence 'vector in (* nc nr ns))))
    (setf field (map '(vector double-float) (lambda (x) (- (coerce x 'double-float) 801.3d0)) field))
    (uiop:with-output-file (*standard-output* #P"/home/paul/polymtl/external/tmc/mc/cesogen.log"
                                              :if-exists :supersede)
      (let ((mesh (progn
                    (contour
                     (mesh:make-uniform-mesh (vector 0 0 0) :dimensions (vector nc nr ns)
                                                            :spacing (vector sc sr ss))
                     field))))
        (cond ((null mesh)
               (format *error-output* "failed to generate~%"))
              (t (serdes:serialize mesh #P"/tmp/skull.ply")))))))

(declaim (ftype (function ((simple-array double-float (*))
                           mesh:uniform-mesh
                           double-float
                           &key (:gradient (or null (simple-array double-float (*)))))
                          (values (simple-array double-float (*))
                                  (simple-array array-index (*)) &optional))
                polygonize/tmc))
(defun polygonize/tmc (field grid isovalue &key gradient)
  (declare (optimize speed)
           ((simple-array double-float (*)) field))
  ;; TODO: Cannot actually calculate the gradient because of the way I close the mesh.
  (let ((gradient (if (eq t gradient) (field-gradient grid field) gradient))
        (points (make-array 0 :element-type 'double-float :adjustable t :fill-pointer 0))
        (normals (make-array 0 :element-type 'double-float :adjustable t :fill-pointer 0))
        (triangles (make-array 0 :element-type 'array-index :adjustable t :fill-pointer 0))
        (origin (mesh:origin grid))
        (spacing (mesh:spacing grid))
        (dimensions (mesh:dimensions grid)))
    (declare ((simple-array double-float (3)) origin spacing)
             ((simple-array array-length (3)) dimensions))
    ;; For debugging, write the TMC's binary format so it can read it.
    ;; Ahhhh it takes TMC 95 ms to generate...
    ;; I wonder how long it will be in Lisp...
    #+(or)
    (uiop:with-output-file (s #P"/home/paul/polymtl/external/tmc/mc/field.bin"
                              :element-type '(unsigned-byte 8)
                              :if-exists :supersede)
      (nibbles:write-ub16/le (aref dimensions 0) s)
      (nibbles:write-ub16/le (aref dimensions 1) s)
      (nibbles:write-ub16/le (aref dimensions 2) s)
      (nibbles:write-ieee-single/le (coerce (aref spacing 0) 'single-float) s)
      (nibbles:write-ieee-single/le (coerce (aref spacing 1) 'single-float) s)
      (nibbles:write-ieee-single/le (coerce (aref spacing 2) 'single-float) s)
      (nibbles:write-ieee-double/le-sequence field s))
    (flet ((add-triangle (i0 i1 i2)
             (let ((length (length triangles)))
               (declare ((vector array-index) triangles))
               (setf triangles (extend-vector triangles 3)
                     (aref triangles (+ length 0)) i0
                     (aref triangles (+ length 1)) i1
                     (aref triangles (+ length 2)) i2))))
      (declare (inline add-triangle))
      (let* ((cube-scalars (make-array 8 :element-type 'double-float))
             (cube-gradients (if (null gradient) nil
                                 (make-array (* 8 3) :element-type 'double-float)))
             (nc (aref dimensions 0))
             (nr (aref dimensions 1))
             (nc*nr (* nc nr))
             ;; TODO: Better initial size based on input.
             (vertex-table (make-hash-table :size 100))
             (cube-id -1))
        (declare (dynamic-extent cube-scalars cube-gradients)
                 (array-index nc*nr))
        ;; To be perfectly clear, I wrote DO-GRID-CUBES as part of my
        ;; unreleased ISORFGEN/GRID package, and adjusted it to depend on
        ;; no other functions for use in CESOGEN/CONTOUR, way before
        ;; porting this version of marching cubes.
        ;;
        ;; Also, some of this, at least filling the cube data, is done
        ;; differently because of the way I store my data.
        ;;
        ;; TODO Swap indices and corners parameter order?
        (do-grid-cubes (indices corners origin spacing dimensions)
          (incf cube-id)
          (let ((intersection-case 0))
            (declare ((unsigned-byte 8) intersection-case))
            ;; Initialize cube data and compute intersection case
            (loop for ci below 8        ; cube indexing
                  for 3*ci from 0 by 3
                  for gi = (aref indices ci) ; grid indexing
                  for 3*gi of-type array-index = (* 3 gi)
                  do (setf (aref cube-scalars ci) (aref field gi))
                     ;; Not actually normals yet.
                     (unless (null gradient)
                       (vreplace cube-gradients gradient :start1 3*ci :start2 3*gi))
                     (when (>= (aref field gi) isovalue)
                       (setf intersection-case (logior intersection-case (ash 1 ci)))))
            (cond
              ((not (eql 105 (aref +mc-ambiguous-triangle-cases+ intersection-case)))
               ;; #+(or)
               (format t "~A tris ~A case ~A lut ~A not p_slice~%"
                       cube-id
                       (floor (length triangles) 3)
                       intersection-case (aref +mc-ambiguous-triangle-cases+ intersection-case))
               (let (;; This stuff may be optimizable.
                     (row-major-index-offsets
                       (make-array 12 :element-type 'fixnum :initial-contents
                                   (symbol-macrolet ((hc 1)
                                                     (hr nc)
                                                     (hs nc*nr))
                                     (list (+ (* 0 hc) (* 0 hr) (* 0 hs))
                                           (+ (* 1 hc) (* 0 hr) (* 0 hs))
                                           (+ (* 0 hc) (* 1 hr) (* 0 hs))
                                           (+ (* 0 hc) (* 0 hr) (* 0 hs))
                                           (+ (* 0 hc) (* 0 hr) (* 1 hs))
                                           (+ (* 1 hc) (* 0 hr) (* 1 hs))
                                           (+ (* 0 hc) (* 1 hr) (* 1 hs))
                                           (+ (* 0 hc) (* 0 hr) (* 1 hs))
                                           (+ (* 0 hc) (* 0 hr) (* 0 hs))
                                           (+ (* 1 hc) (* 0 hr) (* 0 hs))
                                           (+ (* 1 hc) (* 1 hr) (* 0 hs))
                                           (+ (* 0 hc) (* 1 hr) (* 0 hs))))))
                     (edge-offsets
                       (make-array 12 :element-type 'fixnum :initial-contents
                                   (list 0 1 0 1 0 1 0 1 2 2 2 2)))
                     ;; End vertices of an edge.
                     (edge-verts-0 (make-array 12 :element-type 'fixnum :initial-contents
                                               '(0 1 2 0 4 5 6 4 0 1 3 2)))
                     (edge-verts-1 (make-array 12 :element-type 'fixnum :initial-contents
                                               '(1 3 3 2 5 7 7 6 4 5 7 6)))
                     ;; 12 intersections max
                     ;;
                     ;; Ok, current-vertices is the indices.
                     ;; Into a global thing.
                     ;; Where the global thing is the actual points and normals.
                     (current-edge-indices (make-array 12 :element-type 'fixnum))
                     (current-vert-indices (make-array 12 :element-type 'fixnum)))
                 (declare (dynamic-extent row-major-index-offsets
                                          edge-offsets
                                          edge-verts-0 edge-verts-1
                                          current-edge-indices
                                          current-vert-indices))
                 ;; Compute vertices
                 (loop for flag fixnum = 1 then (ash flag 1)
                       for eg below 12
                       for 3*eg fixnum from 0 by 3
                       unless (zerop (logand flag (aref +mc-edge-cases+ intersection-case)))
                         do (let* ((global-edge-index (+ (the array-index
                                                              (* 6 ; cell shift factor
                                                                 (+ (aref indices 0)
                                                                    (aref row-major-index-offsets eg))))
                                                         (aref edge-offsets eg)))
                                   (global-vert-index (gethash global-edge-index vertex-table -1)))
                              (declare (array-index global-edge-index)
                                       ((or (integer -1 -1) array-index) global-vert-index))
                              ;; The global edge index is for fetch in
                              ;; vertex index and edge map.
                              ;; basically map[edge-idx]index-index
                              ;;
                              ;; Apparently it's the vertex global index + edge offset.
                              ;; global index is global_index(ix,iy,iz), which is row-major
                              ;; index.
                              (setf (aref current-edge-indices eg) global-edge-index)
                              #+(or)
                              (format t "gvi ~A hash count ~A ~A~%" global-vert-index (hash-table-count vertex-table) (floor (length points) 3))
                              (cond ((minusp global-vert-index)
                                     ;; FIXME Why do they change?
                                     (let* ((global-vert-index
                                              ;;(hash-table-count vertex-table)
                                              (floor (length points) 3))
                                            (v0 (aref edge-verts-0 eg))
                                            (v1 (aref edge-verts-1 eg))
                                            (3*v0 (the array-index (* 3 v0)))
                                            (3*v1 (the array-index (* 3 v1)))
                                            (f0 (aref cube-scalars v0))
                                            (f1 (aref cube-scalars v1))
                                            ;; FIXME This is not done in Grosso's implementation.
                                            ;; This is similar to what I'm doing in marching tetrahedra.
                                            ;; But maybe I should do even more similar, in that I take
                                            ;; the same vertex if there is a small threshold.
                                            (l (cond ((= f0 f1) 0d0) ; so close that it does not matter which
                                                     (t (/ (- isovalue f0) (- f1 f0))))))
                                       (setf (gethash global-edge-index vertex-table) global-vert-index
                                             (aref current-vert-indices eg) global-vert-index)
                                       ;; Could count the offset manually rather than
                                       ;; using the fill pointer.
                                       (let ((out-start (length points)))
                                         (declare ((array double-float (*)) points))
                                         (setf points (extend-vector points 3))
                                         (vlerp-into points corners corners l
                                                     :out-start out-start :start1 3*v0 :start2 3*v1))
                                       (unless (null gradient)
                                         (let ((out-start (length normals)))
                                           (declare ((array double-float (*)) normals))
                                           (setf normals (extend-vector normals 3))
                                           (vlerp-into normals cube-gradients cube-gradients l
                                                       :out-start out-start :start1 3*v0 :start2 3*v1)
                                           (nvnormalize* normals :start out-start)))))
                                    (t (setf (aref current-vert-indices eg) global-vert-index)))))
                 ;; Compute triangles
                 (loop for tind below 16 by 3
                       for tri-index from (* 16 intersection-case) by 3
                       unless (minusp (aref +mc-triangle-cases+ tri-index))
                         do #+(or)
                            (format t "tri ~A ~A ~A~%"
                                    (aref current-vert-indices (aref +mc-triangle-cases+ (+ tri-index 2)))
                                    (aref current-vert-indices (aref +mc-triangle-cases+ (+ tri-index 1)))
                                    (aref current-vert-indices (aref +mc-triangle-cases+ (+ tri-index 0))))
                            (add-triangle (aref current-vert-indices (aref +mc-triangle-cases+ (+ tri-index 2)))
                                          (aref current-vert-indices (aref +mc-triangle-cases+ (+ tri-index 1)))
                                          (aref current-vert-indices (aref +mc-triangle-cases+ (+ tri-index 0)))))))
              (t
               ;; (format t "p_slice~%")
               ;; #+(or)
               (format t "~A tris ~A case ~A lut ~A p_slice~%"
                       cube-id
                       (floor (length triangles) 3)
                       intersection-case (aref +mc-ambiguous-triangle-cases+ intersection-case))
               (let ((gei-pattern 670526590282893600)
                     ;; FIXME: Init to -1 in not p_slice too?
                     ;; Should it even come into play somewhere??
                     ;; Also, how come they were being initialized to some random values??
                     (current-edge-indices (make-array 12 :element-type 'fixnum :initial-element -1))
                     (current-vert-indices (make-array 12 :element-type 'fixnum :initial-element -1))
                     (e-coord (make-array 12 :element-type 'double-float)))
                   (declare (dynamic-extent current-edge-indices current-vert-indices))
                 ;; Compute vertices.
                 ;; TODO: Put here the above one, after checking it is the same.
                 ;; Or this one if it is faster.
                 (loop for flag fixnum = 1 then (ash flag 1)
                       for eg below 12
                       for 3*eg fixnum from 0 by 3
                       unless (zerop (logand flag (aref +mc-edge-cases+ intersection-case)))
                         do (let* ((shift (* 5 eg))
                                   (global-edge-index
                                     (+ (the array-index
                                             (* 6 ; cell shift factor
                                                (symbol-macrolet ((hc 1)
                                                                  (hr nc)
                                                                  (hs nc*nr))
                                                  (+ (aref indices 0)
                                                     (* hc (logand (ash gei-pattern (- (+ 0 shift))) 1))
                                                     (* hr (logand (ash gei-pattern (- (+ 1 shift))) 1))
                                                     (* hs (logand (ash gei-pattern (- (+ 2 shift))) 1))))))
                                        (logand (ash gei-pattern (- (+ 3 shift))) #x3)))
                                   (global-vert-index (gethash global-edge-index vertex-table -1)))
                              (declare (array-index global-edge-index)
                                       ((or (integer -1 -1) array-index) global-vert-index))
                              (setf (aref current-edge-indices eg) global-edge-index)
                              (multiple-value-bind (v0 v1)
                                  (let ((edge (aref #(16 49 50 32 84 117 118 100 64 81 115 98) eg)))
                                    (values (logand (ash edge -0) #xF)
                                            (logand (ash edge -4) #xF)))
                                (let* ((f0 (aref cube-scalars v0))
                                       (f1 (aref cube-scalars v1))
                                       ;; FIXME This is not done in Grosso's implementation.
                                       ;; This is similar to what I'm doing in marching tetrahedra.
                                       ;; But maybe I should do even more similar, in that I take
                                       ;; the same vertex if there is a small threshold.
                                       (l (cond ((= f0 f1) 0d0) ; so close that it does not matter which
                                                (t (/ (- isovalue f0) (- f1 f0))))))
                                  #+(or)
                                  (format t "f0 ~,6F f1 ~,6F isovalue ~,6F l ~,6F~%" f0 f1 isovalue l)
                                  (setf (aref e-coord eg) l))
                                #+(or)
                                (format t "gvi ~A hash count ~A ~A~%" global-vert-index (hash-table-count vertex-table) (floor (length points) 3))
                                (cond ((minusp global-vert-index)
                                       ;; FIXME Sometimes I call hash-table-count, others
                                       ;; (floor (length points) 3).
                                       ;; Probably hash-table-count is better.
                                       ;; FIXME WHAT??? the hash table count and length points lengths change.
                                       (let* ((global-vert-index
                                                ;;(hash-table-count vertex-table)
                                                (floor (length points) 3))
                                              (3*v0 (the array-index (* 3 v0)))
                                              (3*v1 (the array-index (* 3 v1))))
                                         (setf (gethash global-edge-index vertex-table) global-vert-index
                                               (aref current-vert-indices eg) global-vert-index)
                                         ;; Could count the offset manually rather than
                                         ;; using the fill pointer.
                                         (let ((out-start (length points)))
                                           (declare ((array double-float (*)) points))
                                           (setf points (extend-vector points 3))
                                           (vlerp-into points corners corners (aref e-coord eg)
                                                       :out-start out-start :start1 3*v0 :start2 3*v1))
                                         (unless (null gradient)
                                           (let ((out-start (length normals)))
                                             (declare ((array double-float (*)) normals))
                                             (setf normals (extend-vector normals 3))
                                             (vlerp-into normals cube-gradients cube-gradients (aref e-coord eg)
                                                         :out-start out-start :start1 3*v0 :start2 3*v1)
                                             (nvnormalize* normals :start out-start)))))
                                      (t (setf (aref current-vert-indices eg) global-vert-index))))))
                 #+(or)
                 (format t "verts ~{~A ~}~%" (coerce current-vert-indices 'list))
                 ;; Compute oriented contours
                 (let ((segments (make-array 12 :element-type '(unsigned-byte 8)
                                                :initial-contents '(#xFF #xFF #xFF #xFF
                                                                    #xFF #xFF #xFF #xFF
                                                                    #xFF #xFF #xFF #xFF))))
                   (labels ((segment (e pos)
                            (case pos
                              (0 (logand (ash (aref segments e) -0) #x0F))
                              ;; TODO: Harmonize 1 vs t.
                              (t (logand (ash (aref segments e) -4) #x0F))))
                          (set-segment (e pos val)
                            (declare ((integer 0 (16)) val))
                            (setf (aref segments e)
                                  (ecase pos
                                    (0 (logior (ash val 0) (logand #xF0 (aref segments e))))
                                    (1 (logior (ash val 4) (logand #x0F (aref segments e))))))
                            #+(or)
                            (format t "set e ~A val ~A -> ~A~%" e val (segment e pos)))
                          (unset-segment (e)
                            (setf (aref segments e) #xFF))
                          (segment-set-p (e)
                            (not (eql #xFF (aref segments e))))
                          (face-e (f e)
                            (logand (ash (aref #(291 18277 18696 10859 33719 38305) f)
                                         (- (* 4 e)))
                                    #xF))
                          (face-v (f e)
                            (logand (ash (aref #(12576 25717 5380 29538 8292 30001) f)
                                         (- (* 4 e)))
                                    #xF))
                          (asymptotic-decider (f0 f1 f2 f3)
                            (/ (- (* f0 f3) (* f1 f2))
                               (+ f0 f3 (- f1) (- f2)))))
                     (let ((f-flag (make-array 6 :initial-element nil)))
                       (loop for f below 6
                             for v0 = (face-v f 0)
                             for v1 = (face-v f 1)
                             for v2 = (face-v f 2)
                             for v3 = (face-v f 3)
                             for e0 = (face-e f 0)
                             for e1 = (face-e f 1)
                             for e2 = (face-e f 2)
                             for e3 = (face-e f 3)
                             for f0 = (aref cube-scalars v0)
                             for f1 = (aref cube-scalars v1)
                             for f2 = (aref cube-scalars v2)
                             for f3 = (aref cube-scalars v3)
                             for face-case = (logior (if (>= f0 isovalue) 1 0)
                                                     (if (>= f1 isovalue) 2 0)
                                                     (if (>= f2 isovalue) 4 0)
                                                     (if (>= f3 isovalue) 8 0))
                             do #+(or) (format t "~A ~A ~A ~A ~A ~A ~A ~A ~,6F ~,6F ~,6F ~,6F face-case ~A~%"
                                        v0 v1 v2 v3 e0 e1 e2 e3 f0 f1 f2 f3 face-case)
                                (ecase face-case
                                  ((0 15))
                                  (1 (set-segment e0 0 e3) (set-segment e3 1 e0))
                                  (2 (set-segment e1 0 e0) (set-segment e0 1 e1))
                                  (3 (set-segment e1 0 e3) (set-segment e3 1 e1))
                                  (4 (set-segment e3 0 e2) (set-segment e2 1 e3))
                                  (5 (set-segment e0 0 e2) (set-segment e2 1 e0))
                                  (6 (let ((val (asymptotic-decider f0 f1 f2 f3)))
                                       (cond ((> val isovalue)
                                              (set-segment e3 0 e0) (set-segment e0 1 e3)
                                              (set-segment e1 0 e2) (set-segment e2 1 e1))
                                             ((< val isovalue)
                                              (set-segment e1 0 e0) (set-segment e0 1 e1)
                                              (set-segment e3 0 e2) (set-segment e2 1 e3))
                                             (t
                                              (setf (aref f-flag f) t)
                                              (let ((e-flag 536)
                                                    (ec0 (aref e-coord e0))
                                                    (ec1 (aref e-coord e1))
                                                    (ec2 (aref e-coord e2))
                                                    (ec3 (aref e-coord e3)))
                                                (when (logbitp (ash e-flag (- (* f 2))) 0)
                                                  (setf ec0 (- 1 ec0) ec2 (- 1 ec2)))
                                                (when (logbitp (ash e-flag (- (* f 2))) 1)
                                                  (setf ec1 (- 1 ec1) ec3 (- 1 ec3)))
                                                (cond ((and (< ec1 ec3) (> ec0 ec2))
                                                       (set-segment e1 0 e0) (set-segment e0 1 e1)
                                                       (set-segment e3 0 e2) (set-segment e2 1 e3))
                                                      ((and (> ec1 ec3) (< ec0 ec2))
                                                       (set-segment e3 0 e0) (set-segment e0 1 e3)
                                                       (set-segment e1 0 e2) (set-segment e2 1 e1))
                                                      (t (error "Cannot triangulate face."))))))))
                                  (7 (set-segment e1 0 e2) (set-segment e2 1 e1))
                                  (8 (set-segment e2 0 e1) (set-segment e1 1 e2))
                                  (9 (let ((val (asymptotic-decider f0 f1 f2 f3)))
                                       (cond ((> val isovalue)
                                              (set-segment e0 0 e1) (set-segment e1 1 e0)
                                              (set-segment e2 0 e3) (set-segment e3 1 e2))
                                             ((< val isovalue)
                                              (set-segment e0 0 e3) (set-segment e3 1 e0)
                                              (set-segment e2 0 e1) (set-segment e1 1 e2))
                                             (t
                                              (setf (aref f-flag f) t)
                                              (let ((e-flag 536)
                                                    (ec0 (aref e-coord e0))
                                                    (ec1 (aref e-coord e1))
                                                    (ec2 (aref e-coord e2))
                                                    (ec3 (aref e-coord e3)))
                                                (when (logbitp (ash e-flag (- (* f 2))) 0)
                                                  (setf ec0 (- 1 ec0)
                                                        ec2 (- 1 ec2)))
                                                (when (logbitp (ash e-flag (- (* f 2))) 1)
                                                  (setf ec1 (- 1 ec1)
                                                        ec3 (- 1 ec3)))
                                                (cond ((and (< ec1 ec3) (> ec0 ec2))
                                                       (set-segment e0 0 e1) (set-segment e1 1 e0)
                                                       (set-segment e2 0 e3) (set-segment e3 1 e2))
                                                      ((and (> ec1 ec3) (< ec0 ec2))
                                                       (set-segment e0 0 e3) (set-segment e3 1 e0)
                                                       (set-segment e2 0 e1) (set-segment e1 1 e2))
                                                      (t (error "Cannot triangulate face."))))))))
                                  (10 (set-segment e2 0 e0) (set-segment e0 1 e2))
                                  (11 (set-segment e2 0 e3) (set-segment e3 1 e2))
                                  (12 (set-segment e3 0 e1) (set-segment e1 1 e3))
                                  (13 (set-segment e0 0 e1) (set-segment e1 1 e0))
                                  (14 (set-segment e3 0 e0) (set-segment e0 1 e3))))
                       (let ((%contour-data #xFFFFFFFFFFFF0000)
                             (n-contours 0))
                         (declare ((unsigned-byte 64) %contour-data))
                         ;; The form of %contour-data is
                         ;; IIIIIIIIIIIISSSS, where S is the contour
                         ;; size and I is the index of the edge
                         ;; constituting the contour.
                         ;; There are four contours, so in [0..3], and
                         ;; the indices are in [0..12].
                         (labels ((contour-size (contour)
                                    (logand #xF (ash %contour-data (- (* 4 contour)))))
                                  ((setf contour-size) (new-value contour)
                                    ;; (declare ((integer 0 (16)) new-value)) ; FIXME
                                    (setf %contour-data (logior (logandc2 %contour-data
                                                                          (ash #xF (* 4 contour)))
                                                                (ash new-value (* 4 contour)))))
                                  (contour-edge-shift (contour pos)
                                    (+ 16 ; contour sizes
                                       (* 4
                                          (+ pos
                                             ;; sizes of preceding contours
                                             (let ((sizes (logand %contour-data
                                                                  (1- (ash 1 (* 4 contour))))))
                                               (+ (logand (ash sizes -0) #xF)
                                                  (logand (ash sizes -4) #xF)
                                                  (logand (ash sizes -8) #xF)))))))
                                  (contour-edge (contour pos)
                                    (let ((e (contour-edge-shift contour pos)))
                                      (logand (ash %contour-data (- e)) #xF)))
                                  ((setf contour-edge) (new-value contour pos)
                                    (let ((e (contour-edge-shift contour pos)))
                                      (setf %contour-data (logior (logandc2 %contour-data
                                                                            (ash #xF e))
                                                                  (ash new-value e))))))
                           #+(or)
                           (format t "Debugging segments...~%")
                           #+(or)
                           (loop for e below 12 do
                             (when (segment-set-p e)
                               (format t "~A: ~S ~S~%" e (segment e 0) (segment e 1))))
                           (loop for e below 12 do
                             (when (segment-set-p e)
                               (loop with e-to = (segment e 0)
                                     ;; eIn in Grosso's implementation.
                                     ;; Is it the same?
                                     with e-from = (segment e 1)
                                     with e-start = e
                                     with pos = 0
                                     initially (setf (contour-edge n-contours pos) e-start)
                                     until (eql e-to e-start)
                                     do (incf pos)
                                     #+(or)
                                        (format t "E-START ~A E-TO ~A~%" e-start e-to)
                                        (setf (contour-edge n-contours pos) e-to
                                              e-from e-to
                                              e-to (segment e-from 0))
                                        (unset-segment e-from)
                                     finally (setf (contour-size n-contours) (1+ pos))
                                             (incf n-contours))))
                           (let ((ui (make-array 2 :element-type 'double-float))
                                 (vi (make-array 2 :element-type 'double-float))
                                 (wi (make-array 2 :element-type 'double-float))
                                 (q-sol 0))
                             (declare (dynamic-extent ui vi wi))
                             (let* ((f cube-scalars)
                                    (a (- (* (- (aref f 0) (aref f 1))
                                             (+ (- (aref f 6)) (aref f 7) (aref f 4) (- (aref f 5))))
                                          (* (- (aref f 4) (aref f 5))
                                             (+ (- (aref f 2)) (aref f 3) (aref f 0) (- (aref f 1))))))
                                    (b (+ (* (- isovalue (aref f 0))
                                             (+ (- (aref f 6)) (aref f 7) (aref f 4) (- (aref f 5))))
                                          (* (- (aref f 0) (aref f 1))
                                             (- (aref f 6) (aref f 4)))
                                          (- (* (- isovalue (aref f 4))
                                                (+ (- (aref f 2)) (aref f 3) (aref f 0) (- (aref f 1)))))
                                          (- (* (- (aref f 4) (aref f 5))
                                                (- (aref f 2) (aref f 0))))))
                                    (c (- (* (- isovalue (aref f 0))
                                             (- (aref f 6) (aref f 4)))
                                          (* (- isovalue (aref f 4))
                                             (- (aref f 2) (aref f 0)))))
                                    (d (- (* b b) (* 4 a c))))
                               (when (plusp d)
                                 (setf d (sqrt d))
                                 (cond ((zerop a)
                                        ;; TODO: Original code just ends up with inf or nan in ui0/1.
                                        (setf (aref ui 0) -1d0
                                              (aref ui 1) -1d0
                                              (aref vi 0) -1d0
                                              (aref vi 1) -1d0
                                              (aref wi 0) -1d0
                                              (aref wi 1) -1d0))
                                       (t
                                        (setf (aref ui 0) (/ (- (- b) d) (* 2 a))
                                              (aref ui 1) (/ (+ (- b) d) (* 2 a)))
                                        ;; Could refactor this
                                        (let ((g1 (+ (* (aref f 0) (- 1 (aref ui 0)))
                                                     (* (aref f 1) (aref ui 0))))
                                              (g2 (+ (* (aref f 2) (- 1 (aref ui 0)))
                                                     (* (aref f 3) (aref ui 0)))))
                                          (setf (aref vi 0) (if (= g1 g2) -1d0
                                                                (/ (- isovalue g1) (- g2 g1)))))
                                        (let ((g1 (+ (* (aref f 0) (- 1 (aref ui 1)))
                                                     (* (aref f 1) (aref ui 1))))
                                              (g2 (+ (* (aref f 2) (- 1 (aref ui 1)))
                                                     (* (aref f 3) (aref ui 1)))))
                                          (setf (aref vi 1) (if (= g1 g2) -1d0
                                                                (/ (- isovalue g1) (- g2 g1)))))
                                        (let ((g1 (+ (* (aref f 0) (- 1 (aref ui 0)))
                                                     (* (aref f 1) (aref ui 0))))
                                              (g2 (+ (* (aref f 4) (- 1 (aref ui 0)))
                                                     (* (aref f 5) (aref ui 0)))))
                                          (setf (aref wi 0) (if (= g1 g2) -1d0
                                                                (/ (- isovalue g1) (- g2 g1)))))
                                        (let ((g1 (+ (* (aref f 0) (- 1 (aref ui 1)))
                                                     (* (aref f 1) (aref ui 1))))
                                              (g2 (+ (* (aref f 4) (- 1 (aref ui 1)))
                                                     (* (aref f 5) (aref ui 1)))))
                                          (setf (aref wi 1) (if (= g1 g2) -1d0
                                                                (/ (- isovalue g1) (- g2 g1)))))))
                                 #+(or)
                                 (format t "b ~A d ~A a ~A ui0 ~A ui1 ~A~%" b d a (aref ui 0) (aref ui 1))
                                 (when (aref f-flag 0)
                                   (setf (aref wi (if (< (aref wi 0) (aref wi 1)) 0 1)) 0d0))
                                 (when (aref f-flag 1)
                                   (setf (aref wi (if (> (aref wi 0) (aref wi 1)) 0 1)) 1d0))
                                 (when (aref f-flag 2)
                                   (setf (aref vi (if (< (aref vi 0) (aref vi 1)) 0 1)) 0d0))
                                 (when (aref f-flag 3)
                                   (setf (aref vi (if (> (aref vi 0) (aref vi 1)) 0 1)) 1d0))
                                 (when (aref f-flag 4)
                                   (setf (aref ui (if (< (aref ui 0) (aref ui 1)) 0 1)) 0d0))
                                 (when (aref f-flag 5)
                                   (setf (aref ui (if (> (aref ui 0) (aref ui 1)) 0 1)) 1d0))
                                 (setf q-sol (logior (if (< 0d0 (aref ui 0) 1d0) 1 0)
                                                     (if (< 0d0 (aref ui 1) 1d0) 2 0)
                                                     (if (< 0d0 (aref vi 0) 1d0) 4 0)
                                                     (if (< 0d0 (aref vi 1) 1d0) 8 0)
                                                     (if (< 0d0 (aref wi 0) 1d0) 16 0)
                                                     (if (< 0d0 (aref wi 1) 1d0) 32 0)))))
                             (cond
                               ((eql q-sol #x3F) ; all bits set
                                ;; Probably 'hexagon vertices'
                                (let ((hvt (make-array 18 :element-type 'double-float
                                                          :initial-contents
                                                          (list (aref ui 0) (aref vi 0) (aref wi 0)
                                                                (aref ui 0) (aref vi 0) (aref wi 1)
                                                                (aref ui 1) (aref vi 0) (aref wi 1)
                                                                (aref ui 1) (aref vi 1) (aref wi 1)
                                                                (aref ui 1) (aref vi 1) (aref wi 0)
                                                                (aref ui 0) (aref vi 1) (aref wi 0))))
                                      (%not-tunnel #xF))
                                  (flet ((e-vert (e i)
                                           (let ((flag (logand (ash (aref #(1324855 5299420 16733440) i)
                                                                    (- (* 2 e)))
                                                               3)))
                                             (if (eql flag 3) (aref e-coord e) flag))))
                                    (when (eql 3 n-contours)
                                      ;; FIXME are uc-min and uc-max ints or floats?
                                      (loop with uc-min = (min (aref ui 0) (aref ui 1))
                                            with uc-max = (max (aref ui 0) (aref ui 1))
                                            for contour below n-contours
                                            ;; do (format t "~S ~S~%" uc-min uc-max)
                                            when (eql 3 (contour-size contour))
                                              do (let* ((e0 (contour-edge contour 0))
                                                        (e1 (contour-edge contour 1))
                                                        (e2 (contour-edge contour 2))
                                                        (u-e0 (e-vert e0 0))
                                                        (u-e1 (e-vert e1 0))
                                                        (u-e2 (e-vert e2 0)))
                                                   (when (or (> uc-min (max u-e0 u-e1 u-e2 -2d0))
                                                             (< uc-max (min u-e0 u-e1 u-e2 2d0)))
                                                     ;; FIXME: no masking?
                                                     (setf %not-tunnel contour)
                                                     (add-triangle (aref current-vert-indices e0)
                                                                   (aref current-vert-indices e1)
                                                                   (aref current-vert-indices e2))
                                                     (format t "tri ~A ~A ~A not tunnel~%"
                                                             (aref current-vert-indices e0)
                                                             (aref current-vert-indices e1)
                                                             (aref current-vert-indices e2))))))
                                    ;; blah
                                    (let ((tri-indices (make-array 6 :element-type 'array-index)))
                                      (loop for i below 6
                                            for 3*i = (* 3 i)
                                            for u = (aref hvt (+ 3*i 0))
                                            for v = (aref hvt (+ 3*i 1))
                                            for w = (aref hvt (+ 3*i 2))
                                            do (macrolet ((c (points point-index coord-index)
                                                            `(aref ,points ,(+ coord-index (* 3 point-index))))
                                                          ;; This looks similar to a trilinear interpolation.
                                                          ;; Actually, this is exactly a trilinear interpolation.
                                                          ;; I should implement it somewhere more convenient,
                                                          ;; since I use it also elsewhere.
                                                          ;; Need to make a nice interface-like macro.
                                                          (compute (ps ci)
                                                            `(+ (* (- 1 w)
                                                                   (+ (* (- 1 v)
                                                                         (+ (c ,ps 0 ,ci) (* u (- (c ,ps 1 ,ci) (c ,ps 0 ,ci)))))
                                                                      (* v
                                                                         (+ (c ,ps 2 ,ci) (* u (- (c ,ps 3 ,ci) (c ,ps 2 ,ci)))))))
                                                              (* w
                                                                 (+ (* (- 1 v)
                                                                       (+ (c ,ps 4 ,ci) (* u (- (c ,ps 5 ,ci) (c ,ps 4 ,ci)))))
                                                                    (* v
                                                                       (+ (c ,ps 6 ,ci) (* u (- (c ,ps 7 ,ci) (c ,ps 6 ,ci))))))))))
                                                 (let ((j (length points)))
                                                   (declare ((array double-float (*)) points normals))
                                                   (setf points (extend-vector points 3)
                                                         (aref tri-indices i) (floor j 3)
                                                         (aref points (+ j 0)) (compute corners 0)
                                                         (aref points (+ j 1)) (compute corners 1)
                                                         (aref points (+ j 2)) (compute corners 2))
                                                   (unless (null gradient)
                                                     (setf normals (extend-vector normals 3)
                                                           (aref normals (+ j 0)) (compute cube-gradients 0)
                                                           (aref normals (+ j 1)) (compute cube-gradients 1)
                                                           (aref normals (+ j 2)) (compute cube-gradients 2))
                                                     (nvnormalize* normals :start j)))))
                                      ;; TODO: tri-con is more like a ub8 or something.
                                      ;; Also, what is the meaning of the name...? Connectivity?
                                      (let ((tri-con (make-array 12 :element-type 'fixnum)))
                                        (loop for contour fixnum below n-contours do
                                          (unless (eql contour %not-tunnel)
                                            ;; Tunnels
                                            (let ((contour-size (contour-size contour)))
                                              ;; (format t "ecoord ~{~A ~}~%" (coerce e-coord 'list))
                                              (loop for r below contour-size
                                                    for ci = (contour-edge contour r)
                                                    for u-edge = (e-vert ci 0)
                                                    for v-edge = (e-vert ci 1)
                                                    for w-edge = (e-vert ci 2)
                                                    ;;do (format t "r ~A ci ~A ue ~A ve ~A we ~A~%" r ci u-edge v-edge w-edge)
                                                    ;; This is like looking for the shortest thing.
                                                    do (loop with index = 255
                                                             with dist = 1000d0 ; TODO: What does this mean? Just a big number?
                                                             for s below 6
                                                             for 3*s = (* 3 s)
                                                             for val = (sqnorm
                                                                        (- u-edge (aref hvt (+ 3*s 0)))
                                                                        (- v-edge (aref hvt (+ 3*s 1)))
                                                                        (- w-edge (aref hvt (+ 3*s 2))))
                                                             ;; do (format t "s ~A val ~A" s val)
                                                             when (< val dist)
                                                               do (setf index s dist val)
                                                                  ;; (format t " -> index ~A dist ~A~%" index dist)
                                                             ;; else do (format t "~%")
                                                             finally (setf (aref tri-con ci) index)))
                                              (format t "tcon ~{~A~^ ~}~%" (coerce tri-con 'list))
                                              (flet ((distance-ring-ints-modulo (d1 d2) ; name??
                                                       (declare (fixnum d1 d2))
                                                       (let ((r (abs (- d1 d2))))
                                                         (if (> r 2) (- 6 r) r)))
                                                     (midpoint-ring-int-modulo (d1 d2)
                                                       (declare (fixnum d1 d2))
                                                       (let ((dmin (min d1 d2))
                                                             (dmax (max d1 d2)))
                                                         (if (eql dmin (mod (+ 2 dmax) 6))
                                                             (mod (1+ dmax) 6)
                                                             (* 1/2 (+ dmin dmax))))))
                                                (loop for r below contour-size
                                                      for tid1 = (contour-edge contour r)
                                                      for tid2 = (contour-edge contour (mod (1+ r) contour-size))
                                                      for cid1 = (aref tri-con tid1)
                                                      for cid2 = (aref tri-con tid2)
                                                      for idist = (distance-ring-ints-modulo cid1 cid2)
                                                      do (case idist
                                                           (0 (add-triangle (aref current-vert-indices tid1)
                                                                            (aref current-vert-indices tid2)
                                                                            (aref tri-indices cid1))
                                                            (format t "tri ~A ~A ~A ring ints 0~%"
                                                                    (aref current-vert-indices tid1)
                                                                    (aref current-vert-indices tid2)
                                                                    (aref tri-indices cid1)))
                                                           (1 (let* ((3*cid1 (* 3 cid1))
                                                                     (3*cid2 (* 3 cid2))
                                                                     (l1 (sqnorm (- (e-vert tid1 0) (aref hvt (+ 3*cid2 0)))
                                                                                 (- (e-vert tid1 1) (aref hvt (+ 3*cid2 1)))
                                                                                 (- (e-vert tid1 2) (aref hvt (+ 3*cid2 2)))))
                                                                     (l2 (sqnorm (- (e-vert tid2 0) (aref hvt (+ 3*cid1 0)))
                                                                                 (- (e-vert tid2 1) (aref hvt (+ 3*cid1 1)))
                                                                                 (- (e-vert tid2 2) (aref hvt (+ 3*cid1 2))))))
                                                                (declare (array-index 3*cid1 3*cid2))
                                                                ;; Triangulate along shortest diagonal
                                                                (cond ((< l1 l2)
                                                                       (add-triangle (aref current-vert-indices tid1)
                                                                                     (aref current-vert-indices tid2)
                                                                                     (aref tri-indices cid2))
                                                                       (add-triangle (aref current-vert-indices tid1)
                                                                                     (aref tri-indices cid2)
                                                                                     (aref tri-indices cid1))
                                                                       (format t "tri ~A ~A ~A | ~A ~A ~A ring ints 1~%"
                                                                               (aref current-vert-indices tid1)
                                                                               (aref current-vert-indices tid2)
                                                                               (aref tri-indices cid2)
                                                                               (aref current-vert-indices tid1)
                                                                               (aref tri-indices cid2)
                                                                               (aref tri-indices cid1)))
                                                                      (t
                                                                       (add-triangle (aref current-vert-indices tid1)
                                                                                     (aref current-vert-indices tid2)
                                                                                     (aref tri-indices cid1))
                                                                       (add-triangle (aref current-vert-indices tid2)
                                                                                     (aref tri-indices cid2)
                                                                                     (aref tri-indices cid1))
                                                                       (format t "tri ~A ~A ~A | ~A ~A ~A ring ints 1~%"
                                                                               (aref current-vert-indices tid1)
                                                                               (aref current-vert-indices tid2)
                                                                               (aref tri-indices cid1)
                                                                               (aref current-vert-indices tid2)
                                                                               (aref tri-indices cid2)
                                                                               (aref tri-indices cid1))))))
                                                           (2 (let ((cidm (midpoint-ring-int-modulo cid1 cid2)))
                                                                (add-triangle (aref current-vert-indices tid1)
                                                                              (aref current-vert-indices tid2)
                                                                              (aref tri-indices cidm))
                                                                (add-triangle (aref current-vert-indices tid1)
                                                                              (aref tri-indices cidm)
                                                                              (aref tri-indices cid1))
                                                                (add-triangle (aref current-vert-indices tid2)
                                                                              (aref tri-indices cid2)
                                                                              (aref tri-indices cidm))
                                                                (format t "tri ~A ~A ~A | ~A ~A ~A | ~A ~A ~A ring ints 2~%"
                                                                        (aref current-vert-indices tid1)
                                                                        (aref current-vert-indices tid2)
                                                                        (aref tri-indices cidm)
                                                                        (aref current-vert-indices tid1)
                                                                        (aref tri-indices cidm)
                                                                        (aref tri-indices cid1)
                                                                        (aref current-vert-indices tid2)
                                                                        (aref tri-indices cid2)
                                                                        (aref tri-indices cidm))))))))))
                                        (when (eql 1 n-contours)
                                          (cond ((let ((s (<= (asymptotic-decider (aref cube-scalars 0)
                                                                                  (aref cube-scalars 1)
                                                                                  (aref cube-scalars 2)
                                                                                  (aref cube-scalars 3))
                                                              isovalue)))
                                                   (if (< (aref wi 1) (aref wi 0)) (not s) s))
                                                 (add-triangle (aref tri-indices 0)
                                                               (aref tri-indices 2)
                                                               (aref tri-indices 1))
                                                 (add-triangle (aref tri-indices 2)
                                                               (aref tri-indices 4)
                                                               (aref tri-indices 3))
                                                 (add-triangle (aref tri-indices 0)
                                                               (aref tri-indices 5)
                                                               (aref tri-indices 4))
                                                 (add-triangle (aref tri-indices 0)
                                                               (aref tri-indices 4)
                                                               (aref tri-indices 2))
                                                 (format t "tri ~A ~A ~A | ~A ~A ~A | ~A ~A ~A | ~A ~A ~A of_~%"
                                                         (aref tri-indices 0)
                                                         (aref tri-indices 2)
                                                         (aref tri-indices 1)
                                                         (aref tri-indices 2)
                                                         (aref tri-indices 4)
                                                         (aref tri-indices 3)
                                                         (aref tri-indices 0)
                                                         (aref tri-indices 5)
                                                         (aref tri-indices 4)
                                                         (aref tri-indices 0)
                                                         (aref tri-indices 4)
                                                         (aref tri-indices 2)))
                                                (t
                                                 (add-triangle (aref tri-indices 0)
                                                               (aref tri-indices 1)
                                                               (aref tri-indices 2))
                                                 (add-triangle (aref tri-indices 2)
                                                               (aref tri-indices 3)
                                                               (aref tri-indices 4))
                                                 (add-triangle (aref tri-indices 0)
                                                               (aref tri-indices 4)
                                                               (aref tri-indices 5))
                                                 (add-triangle (aref tri-indices 0)
                                                               (aref tri-indices 2)
                                                               (aref tri-indices 4))
                                                 (format t "tri ~A ~A ~A | ~A ~A ~A | ~A ~A ~A | ~A ~A ~A of_~%"
                                                         (aref tri-indices 0)
                                                         (aref tri-indices 1)
                                                         (aref tri-indices 2)
                                                         (aref tri-indices 2)
                                                         (aref tri-indices 3)
                                                         (aref tri-indices 4)
                                                         (aref tri-indices 0)
                                                         (aref tri-indices 4)
                                                         (aref tri-indices 5)
                                                         (aref tri-indices 0)
                                                         (aref tri-indices 2)
                                                         (aref tri-indices 4))))))))))
                               (t
                                (flet ((n-qsols-face (f q-sol)
                                         (labels ((logande2 (integer1 integer2)
                                                    (eql (logand integer1 integer2) integer2))
                                                  (logande2-int (integer1 integer2)
                                                    (if (logande2 integer1 integer2) 1 0)))
                                           (declare (inline logande2 logande2-int))
                                           (ecase f
                                             (0 (+ (logande2-int q-sol #x05) (logande2-int q-sol #x0A)))
                                             (1 (+ (logande2-int q-sol #x11) (logande2-int q-sol #x22)))
                                             (2 (+ (logande2-int q-sol #x18) (logande2-int q-sol #x24)))))))
                                  (let* ((n-u (n-qsols-face 0 q-sol))
                                         (n-v (n-qsols-face 1 q-sol))
                                         (n-w (n-qsols-face 2 q-sol))
                                         (n-t (+ n-u n-v n-w)))
                                    (cond
                                      ((or (eql n-t n-u) (eql n-t n-v) (eql n-t n-w))
                                       (flet ((add-triangle* (contour i0 i1 i2)
                                                (add-triangle (aref current-vert-indices (contour-edge contour i0))
                                                              (aref current-vert-indices (contour-edge contour i1))
                                                              (aref current-vert-indices (contour-edge contour i2)))))
                                         (declare (inline add-triangle*))
                                         (loop for contour fixnum below n-contours do
                                           (case (contour-size contour)
                                             (3
                                              (add-triangle* contour 0 1 2)
                                              (format t "tri ~A ~A ~A no tunnel 3~%"
                                                      (aref current-vert-indices (contour-edge contour 0))
                                                      (aref current-vert-indices (contour-edge contour 1))
                                                      (aref current-vert-indices (contour-edge contour 2))))
                                             (4
                                              (add-triangle* contour 0 1 2)
                                              (add-triangle* contour 0 2 3)
                                              (format t "tri ~A ~A ~A | ~A ~A ~A no tunnel 4~%"
                                                      (aref current-vert-indices (contour-edge contour 0))
                                                      (aref current-vert-indices (contour-edge contour 1))
                                                      (aref current-vert-indices (contour-edge contour 2))
                                                      (aref current-vert-indices (contour-edge contour 0))
                                                      (aref current-vert-indices (contour-edge contour 2))
                                                      (aref current-vert-indices (contour-edge contour 3))))
                                             (5
                                              (add-triangle* contour 0 1 2)
                                              (add-triangle* contour 0 2 3)
                                              (add-triangle* contour 0 3 4)
                                              (format t "tri ~A ~A ~A | ~A ~A ~A | ~A ~A ~A no tunnel 5~%"
                                                      (aref current-vert-indices (contour-edge contour 0))
                                                      (aref current-vert-indices (contour-edge contour 1))
                                                      (aref current-vert-indices (contour-edge contour 2))
                                                      (aref current-vert-indices (contour-edge contour 0))
                                                      (aref current-vert-indices (contour-edge contour 2))
                                                      (aref current-vert-indices (contour-edge contour 3))
                                                      (aref current-vert-indices (contour-edge contour 0))
                                                      (aref current-vert-indices (contour-edge contour 3))
                                                      (aref current-vert-indices (contour-edge contour 4))))
                                             (6
                                              (add-triangle* contour 0 1 3)
                                              (add-triangle* contour 1 2 3)
                                              (add-triangle* contour 0 3 4)
                                              (add-triangle* contour 0 4 5)
                                              (format t "tri ~A ~A ~A | ~A ~A ~A | ~A ~A ~A | ~A ~A ~A no tunnel 6~%"
                                                      (aref current-vert-indices (contour-edge contour 0))
                                                      (aref current-vert-indices (contour-edge contour 1))
                                                      (aref current-vert-indices (contour-edge contour 3))
                                                      (aref current-vert-indices (contour-edge contour 1))
                                                      (aref current-vert-indices (contour-edge contour 2))
                                                      (aref current-vert-indices (contour-edge contour 3))
                                                      (aref current-vert-indices (contour-edge contour 0))
                                                      (aref current-vert-indices (contour-edge contour 3))
                                                      (aref current-vert-indices (contour-edge contour 4))
                                                      (aref current-vert-indices (contour-edge contour 0))
                                                      (aref current-vert-indices (contour-edge contour 4))
                                                      (aref current-vert-indices (contour-edge contour 5))))))))
                                      (t
                                       (macrolet ((fs (i j)
                                                    `(aref fs ,(+ j (* 2 i)))))
                                         (let* ((fs (make-array 6 :element-type 'fixnum :initial-contents
                                                                (list (logand (ash q-sol -0) 1)
                                                                      (logand (ash q-sol -1) 1)
                                                                      (logand (ash q-sol -2) 1)
                                                                      (logand (ash q-sol -3) 1)
                                                                      (logand (ash q-sol -4) 1)
                                                                      (logand (ash q-sol -5) 1))))
                                                (fc1 (+ (* (fs 0 0) (fs 1 0)) (* (fs 0 1) (fs 1 1))))
                                                (fc2 (+ (* (fs 0 0) (fs 2 0)) (* (fs 0 1) (fs 2 1))))
                                                (fc3 (+ (* (fs 1 0) (fs 2 1)) (* (fs 1 1) (fs 2 0))))
                                                (u 0d0)
                                                (v 0d0)
                                                (w 0d0))
                                           (case (+ fc1 fc2 fc3)
                                             (2 (cond
                                                  ((zerop fc1)
                                                   (setf u (+ (* (fs 0 0) (aref ui 0)) (* (fs 0 1) (aref ui 1)))
                                                         v (+ (* (fs 1 0) (aref vi 0)) (* (fs 1 1) (aref vi 1)))
                                                         w (+ (* (fs 1 0) (aref wi 1)) (* (fs 1 1) (aref wi 0)))))
                                                  ((zerop fc2)
                                                   (setf u (+ (* (fs 0 0) (aref ui 0)) (* (fs 0 1) (aref ui 1)))
                                                         v (+ (* (fs 0 0) (aref vi 0)) (* (fs 0 1) (aref vi 1)))
                                                         w (+ (* (fs 0 0) (aref wi 1)) (* (fs 0 1) (aref wi 0)))))
                                                  ((zerop fc3)
                                                   (setf u (+ (* (fs 1 0) (aref ui 0)) (* (fs 1 1) (aref ui 1)))
                                                         v (+ (* (fs 1 0) (aref vi 0)) (* (fs 1 1) (aref vi 1)))
                                                         w (+ (* (fs 1 0) (aref wi 0)) (* (fs 1 1) (aref wi 1)))))))
                                             (3 (setf u (/ (+ (* (fs 0 0) (aref ui 0)) (* (fs 0 1) (aref ui 1)))
                                                           (+ (fs 0 0) (fs 0 1)))
                                                      v (/ (+ (* (fs 1 0) (aref vi 0)) (* (fs 1 1) (aref vi 1)))
                                                           (+ (fs 1 0) (fs 1 1)))
                                                      w (/ (+ (* (fs 2 0) (aref wi 0)) (* (fs 2 1) (aref wi 1)))
                                                           (+ (fs 2 0) (fs 2 1)))))
                                             (4 (cond
                                                  ((eql 1 (+ (fs 0 0) (fs 0 1)))
                                                   (setf u (+ (* (fs 0 0) (aref ui 0)) (* (fs 0 1) (aref ui 1)))
                                                         v (+ (* (fs 0 0) (aref vi 0)) (* (fs 0 1) (aref vi 1)))
                                                         w (+ (* (fs 0 0) (aref wi 0)) (* (fs 0 1) (aref wi 1)))))
                                                  ((eql 1 (+ (fs 1 0) (fs 1 1)))
                                                   (setf u (+ (* (fs 1 0) (aref ui 0)) (* (fs 1 1) (aref ui 1)))
                                                         v (+ (* (fs 1 0) (aref vi 0)) (* (fs 1 1) (aref vi 1)))
                                                         w (+ (* (fs 1 1) (aref wi 0)) (* (fs 1 0) (aref wi 1)))))
                                                  ((eql 1 (+ (fs 2 0) (fs 2 1)))
                                                   (setf u (+ (* (fs 2 0) (aref ui 0)) (* (fs 2 1) (aref ui 1)))
                                                         v (+ (* (fs 2 1) (aref vi 0)) (* (fs 2 0) (aref vi 1)))
                                                         w (+ (* (fs 2 0) (aref wi 0)) (* (fs 2 1) (aref wi 1))))))))
                                           (loop with point-p = nil
                                                 with last-point-index = (floor (length points) 3)
                                                 for contour fixnum below n-contours
                                                 for contour-size = (contour-size contour)
                                                 if (eql 3 contour-size)
                                                   do (add-triangle (aref current-vert-indices (contour-edge contour 0))
                                                                    (aref current-vert-indices (contour-edge contour 1))
                                                                    (aref current-vert-indices (contour-edge contour 2)))
                                                      (format t "tri ~A ~A ~A pt_used false~%"
                                                              (aref current-vert-indices (contour-edge contour 0))
                                                              (aref current-vert-indices (contour-edge contour 1))
                                                              (aref current-vert-indices (contour-edge contour 2)))
                                                 else
                                                   do (setf point-p t)
                                                      ;; Maybe not tri; original was 't'
                                                      (loop for tri below contour-size do
                                                        (add-triangle (aref current-vert-indices
                                                                            (contour-edge contour tri))
                                                                      (aref current-vert-indices
                                                                            (contour-edge contour
                                                                                          (mod (1+ tri) contour-size)))
                                                                      last-point-index)
                                                        (format t "tri ~A(~A) ~A(~A) ~A pt_used true t ~A contour #x~16,'0X~%"
                                                                (aref current-vert-indices (contour-edge contour tri))
                                                                (contour-edge contour tri)
                                                                (aref current-vert-indices (contour-edge contour (mod (1+ tri) contour-size)))
                                                                (contour-edge contour (mod (1+ tri) contour-size))
                                                                last-point-index
                                                                tri
                                                                %contour-data))
                                                 finally
                                                    ;; This macro is the same as above.
                                                    ;; Factor out somehow.
                                                    (macrolet ((c (points point-index coord-index)
                                                                 `(aref ,points ,(+ coord-index (* 3 point-index))))
                                                               ;; This looks similar to a trilinear interpolation.
                                                               (compute (ps ci)
                                                                 `(+ (* (- 1 w)
                                                                        (+ (* (- 1 v)
                                                                              (+ (c ,ps 0 ,ci) (* u (- (c ,ps 1 ,ci) (c ,ps 0 ,ci)))))
                                                                           (* v
                                                                              (+ (c ,ps 2 ,ci) (* u (- (c ,ps 3 ,ci) (c ,ps 2 ,ci)))))))
                                                                   (* w
                                                                      (+ (* (- 1 v)
                                                                            (+ (c ,ps 4 ,ci) (* u (- (c ,ps 5 ,ci) (c ,ps 4 ,ci)))))
                                                                         (* v
                                                                            (+ (c ,ps 6 ,ci) (* u (- (c ,ps 7 ,ci) (c ,ps 6 ,ci))))))))))
                                                      (let ((j (length points)))
                                                        (declare ((array double-float (*)) points normals))
                                                        (setf points (extend-vector points 3)
                                                              (aref points (+ j 0)) (compute corners 0)
                                                              (aref points (+ j 1)) (compute corners 1)
                                                              (aref points (+ j 2)) (compute corners 2))
                                                        (unless (null gradient)
                                                          (setf normals (extend-vector normals 3)
                                                                (aref normals (+ j 0)) (compute cube-gradients 0)
                                                                (aref normals (+ j 1)) (compute cube-gradients 1)
                                                                (aref normals (+ j 2)) (compute cube-gradients 2))
                                                          (nvnormalize* normals :start j))))))))))))))))))))))))))
    (values (copy-seq points) (copy-seq triangles))))

;;; mcGL has the .iso and .csg files, the former for isosurface values,
;;; the latter for combinations, e.g., unions, etc.
;;; the format is different from mine though.
;;; There is -r[xyz] for the resolution.

;;; TODO Maybe worth keeping original marching cubes?
;;; It might be faster.
;;; And for those situations where there is no issue, it's fine no?
;;; Though actually, in the optimization it might result in situations
;;; where there is a failure because it is not watertight.
;;;
;;; FIXME Sent emails to lewiner and custódio, waiting for replies.
