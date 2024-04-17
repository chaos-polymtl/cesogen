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

(declaim (ftype (function (mesh:uniform-mesh (or function vector))
                          (values mesh:triangle-mesh &optional))
                contour))
(defun contour (grid field)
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
      #+(or)
      (multiple-value-bind (points cells)
          (polygonize closed-values
                      (make-instance
                       'mesh:uniform-mesh
                       :origin (map '(vector double-float) #'- origin spacing)
                       :spacing spacing
                       :dimensions (make-array 3 :element-type 'array-length
                                                 :initial-contents (list nc nr ns)))
                      0d0)
        (mesh:make-triangle-mesh points cells))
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
                                            '(vector array-index))))))))))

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

(declaim (ftype (function ((simple-array double-float (*))
                           mesh:uniform-mesh
                           double-float
                           &key (:gradient (or null (simple-array double-float (*)))))
                          (values (simple-array double-float (*))
                                  (simple-array array-index (*)) &optional))
                polygonize/rgmc))
(defun polygonize/rgmc (field grid isovalue &key gradient)
  (declare (optimize speed)
           ((simple-array double-float (*)) field))
  (let ((gradient (if (null gradient) (field-gradient grid field) gradient))
        (points (make-array 0 :element-type 'double-float :adjustable t :fill-pointer 0))
        (normals (make-array 0 :element-type 'double-float :adjustable t :fill-pointer 0))
        (triangles (make-array 0 :element-type 'array-index :adjustable t :fill-pointer 0))
        (origin (mesh:origin grid))
        (spacing (mesh:spacing grid))
        (dimensions (mesh:dimensions grid)))
    (declare ((simple-array double-float (3)) origin spacing)
             ((simple-array array-length (3)) dimensions))
    (let* ((cube-scalars (make-array 8 :element-type 'double-float))
           (cube-gradients (make-array (* 8 3) :element-type 'double-float))
           (nc (aref dimensions 0))
           (nr (aref dimensions 1))
           (nc*nr (* nc nr))
           ;; TODO: Better initial size based on input.
           (vertex-table (make-hash-table :size 100)))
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
        (let ((intersection-case 0))
          (declare ((unsigned-byte 8) intersection-case))
          ;; Initialize cube data and compute intersection case
          (loop for ci below 8           ; cube indexing
                for 3*ci from 0 by 3
                for gi = (aref indices ci) ; grid indexing
                for 3*gi of-type array-index = (* 3 gi)
                do (setf (aref cube-scalars ci) (aref field gi))
                   ;; Not actually normals yet.
                   (vreplace cube-gradients gradient :start1 3*ci :start2 3*gi)
                   (when (>= (aref field gi) isovalue)
                     (setf intersection-case (logior intersection-case ci))))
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
            (cond
              ((eql 105 (aref +mc-ambiguous-triangle-cases+ intersection-case))
               (p-slice))
              (t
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
                            (cond ((minusp global-vert-index)
                                   (let* ((global-vert-index (hash-table-count vertex-table))
                                          (v0 (aref edge-verts-0 eg))
                                          (v1 (aref edge-verts-1 eg))
                                          (3*v0 (the array-index (* 3 v0)))
                                          (3*v1 (the array-index (* 3 v1)))
                                          (l (/ (- isovalue (aref cube-scalars v0))
                                                (- (aref cube-scalars v1) (aref cube-scalars v0)))))
                                     (setf (gethash global-edge-index vertex-table) global-vert-index
                                           (aref current-vert-indices eg) global-vert-index)
                                     ;; Could count the offset manually rather than
                                     ;; using the fill pointer.
                                     (let ((out-start (length points)))
                                       (declare ((simple-array double-float (*)) points))
                                       (setf points (extend-vector points 3))
                                       (vlerp-into points corners corners l
                                                   :out-start out-start :start1 3*v0 :start2 3*v1))
                                     (let ((out-start (length normals)))
                                       (declare ((simple-array double-float (*)) normals))
                                       (setf normals (extend-vector normals 3))
                                       (vlerp-into normals cube-gradients cube-gradients l
                                                   :out-start out-start :start1 3*v0 :start2 3*v1)
                                       (nvnormalize* normals :start out-start))))
                                  (t (setf (aref current-vert-indices eg) global-vert-index)))))
               ;; Compute triangles
               (loop for tind below 16 by 3
                     for tri-index from (* 16 intersection-case) by 3
                     unless (minusp (aref +mc-triangle-cases+ tri-index))
                       do (let ((i (length triangles)))
                            (declare ((simple-array array-index (*)) triangles))
                            (setf triangles (extend-vector triangles 3)
                                  (aref triangles (+ i 0))
                                  (aref current-vert-indices (aref +mc-triangle-cases+ (+ tri-index 2)))
                                  (aref triangles (+ i 1))
                                  (aref current-vert-indices (aref +mc-triangle-cases+ (+ tri-index 1)))
                                  (aref triangles (+ i 2))
                                  (aref current-vert-indices (aref +mc-triangle-cases+ (+ tri-index 0))))))))))))
    (values (copy-seq points) (copy-seq triangles))))

;;;* Marching cubes
;;;
;;; Originally written in C++ by Thomas Lewiner in 2009 [1,2], improved
;;; by Lis Custódio in 2013 [2,3], ported to Common Lisp.
;;; The authors of the Lewiner implementation apparently are fine with
;;; the code being included in permissively licensed open source
;;; projects [5].
;;;
;;; [1]: http://thomas.lewiner.org/srcs/marching_cubes_jgt.zip
;;; [2]: http://thomas.lewiner.org/pdfs/marching_cubes_jgt.pdf
;;; [3]: https://github.com/liscustodio/modified_mc33
;;; [4]: https://doi.org/10.1016/j.cag.2013.04.004
;;; [5]: https://github.com/scikit-image/scikit-image/pull/469#issuecomment-15559164

;;; i->x
;;; j->y
;;; k->z
;;; but I may use c r s
;;;
;;; verts tris
;;; dimensions
;;; field
;;; cube[8]
;;; lut entry
;;; case
;;; config
;;; subconfig

(defmacro define-mc-table (name dimensions &body body)
  (assert (stringp (first body)))
  (let ((docstring (if (stringp (second body)) (first body) nil)))
    `(defparameter ,name
       (make-array ,(reduce #'* dimensions)
                   :element-type '(signed-byte 8)
                   :initial-contents
                   ',(loop for (string values)
                             on (if (null docstring) body (rest body))
                               by #'cddr
                           do (assert (stringp string))
                           append (a:flatten values)))
       ,@(if (null docstring) '() `(,docstring)))))

;;;** Tables

(define-mc-table +mc-cases+ (256 2)
  "case mapping

For each of the possible vertex states listed in this table there is a
specific triangulation of the edge intersection points.  The table lists
all of them in the form of 0-5 edge triples with the list terminated by
the invalid value -1.  For example: case[3] list the 2 triangles
formed when cube[0] and cube[1] are inside of the surface, but the rest of
the cube is not.

Cube description:
        7 ________ 6           _____6__             ________
        /|       /|         7/|       /|          /|       /|
      /  |     /  |        /  |     /5 |        /  6     /  |
  4 /_______ /    |      /__4____ /    10     /_______3/    |
   |     |  |5    |     |    11  |     |     |     |  |   2 |
   |    3|__|_____|2    |     |__|__2__|     | 4   |__|_____|
   |    /   |    /      8   3/   9    /      |    /   |    /
   |  /     |  /        |  /     |  /1       |  /     5  /
   |/_______|/          |/___0___|/          |/_1_____|/
  0          1        0          1"
  "  0:                          " ( 0  -1 )
  "  1: 0,                       " ( 1   0 )
  "  2:    1,                    " ( 1   1 )
  "  3: 0, 1,                    " ( 2   0 )
  "  4:       2,                 " ( 1   2 )
  "  5: 0,    2,                 " ( 3   0 )
  "  6:    1, 2,                 " ( 2   3 )
  "  7: 0, 1, 2,                 " ( 5   0 )
  "  8:          3,              " ( 1   3 )
  "  9: 0,       3,              " ( 2   1 )
  " 10:    1,    3,              " ( 3   3 )
  " 11: 0, 1,    3,              " ( 5   1 )
  " 12:       2, 3,              " ( 2   5 )
  " 13: 0,    2, 3,              " ( 5   4 )
  " 14:    1, 2, 3,              " ( 5   9 )
  " 15: 0, 1, 2, 3,              " ( 8   0 )
  " 16:             4,           " ( 1   4 )
  " 17: 0,          4,           " ( 2   2 )
  " 18:    1,       4,           " ( 3   4 )
  " 19: 0, 1,       4,           " ( 5   2 )
  " 20:       2,    4,           " ( 4   2 )
  " 21: 0,    2,    4,           " ( 6   2 )
  " 22:    1, 2,    4,           " ( 6   9 )
  " 23: 0, 1, 2,    4,           " (11   0 )
  " 24:          3, 4,           " ( 3   8 )
  " 25: 0,       3, 4,           " ( 5   5 )
  " 26:    1,    3, 4,           " ( 7   3 )
  " 27: 0, 1,    3, 4,           " ( 9   1 )
  " 28:       2, 3, 4,           " ( 6  16 )
  " 29: 0,    2, 3, 4,           " (14   3 )
  " 30:    1, 2, 3, 4,           " (12  12 )
  " 31: 0, 1, 2, 3, 4,           " ( 5  24 )
  " 32:                5,        " ( 1   5 )
  " 33: 0,             5,        " ( 3   1 )
  " 34:    1,          5,        " ( 2   4 )
  " 35: 0, 1,          5,        " ( 5   3 )
  " 36:       2,       5,        " ( 3   6 )
  " 37: 0,    2,       5,        " ( 7   0 )
  " 38:    1, 2,       5,        " ( 5  10 )
  " 39: 0, 1, 2,       5,        " ( 9   0 )
  " 40:          3,    5,        " ( 4   3 )
  " 41: 0,       3,    5,        " ( 6   4 )
  " 42:    1,    3,    5,        " ( 6  11 )
  " 43: 0, 1,    3,    5,        " (14   1 )
  " 44:       2, 3,    5,        " ( 6  17 )
  " 45: 0,    2, 3,    5,        " (12   4 )
  " 46:    1, 2, 3,    5,        " (11   6 )
  " 47: 0, 1, 2, 3,    5,        " ( 5  25 )
  " 48:             4, 5,        " ( 2   8 )
  " 49: 0,          4, 5,        " ( 5   7 )
  " 50:    1,       4, 5,        " ( 5  12 )
  " 51: 0, 1,       4, 5,        " ( 8   1 )
  " 52:       2,    4, 5,        " ( 6  18 )
  " 53: 0,    2,    4, 5,        " (12   5 )
  " 54:    1, 2,    4, 5,        " (14   7 )
  " 55: 0, 1, 2,    4, 5,        " ( 5  28 )
  " 56:          3, 4, 5,        " ( 6  21 )
  " 57: 0,       3, 4, 5,        " (11   4 )
  " 58:    1,    3, 4, 5,        " (12  15 )
  " 59: 0, 1,    3, 4, 5,        " ( 5  30 )
  " 60:       2, 3, 4, 5,        " (10   5 )
  " 61: 0,    2, 3, 4, 5,        " ( 6  32 )
  " 62:    1, 2, 3, 4, 5,        " ( 6  39 )
  " 63: 0, 1, 2, 3, 4, 5,        " ( 2  12 )
  " 64:                   6,     " ( 1   6 )
  " 65: 0,                6,     " ( 4   0 )
  " 66:    1,             6,     " ( 3   5 )
  " 67: 0, 1,             6,     " ( 6   0 )
  " 68:       2,          6,     " ( 2   6 )
  " 69: 0,    2,          6,     " ( 6   3 )
  " 70:    1, 2,          6,     " ( 5  11 )
  " 71: 0, 1, 2,          6,     " (14   0 )
  " 72:          3,       6,     " ( 3   9 )
  " 73: 0,       3,       6,     " ( 6   5 )
  " 74:    1,    3,       6,     " ( 7   4 )
  " 75: 0, 1,    3,       6,     " (12   1 )
  " 76:       2, 3,       6,     " ( 5  14 )
  " 77: 0,    2, 3,       6,     " (11   3 )
  " 78:    1, 2, 3,       6,     " ( 9   4 )
  " 79: 0, 1, 2, 3,       6,     " ( 5  26 )
  " 80:             4,    6,     " ( 3  10 )
  " 81: 0,          4,    6,     " ( 6   6 )
  " 82:    1,       4,    6,     " ( 7   5 )
  " 83: 0, 1,       4,    6,     " (12   2 )
  " 84:       2,    4,    6,     " ( 6  19 )
  " 85: 0,    2,    4,    6,     " (10   1 )
  " 86:    1, 2,    4,    6,     " (12  13 )
  " 87: 0, 1, 2,    4,    6,     " ( 6  24 )
  " 88:          3, 4,    6,     " ( 7   7 )
  " 89: 0,       3, 4,    6,     " (12   9 )
  " 90:    1,    3, 4,    6,     " (13   1 )
  " 91: 0, 1,    3, 4,    6,     " ( 7   9 )
  " 92:       2, 3, 4,    6,     " (12  20 )
  " 93: 0,    2, 3, 4,    6,     " ( 6  33 )
  " 94:    1, 2, 3, 4,    6,     " ( 7  13 )
  " 95: 0, 1, 2, 3, 4,    6,     " ( 3  12 )
  " 96:                5, 6,     " ( 2  10 )
  " 97: 0,             5, 6,     " ( 6   7 )
  " 98:    1,          5, 6,     " ( 5  13 )
  " 99: 0, 1,          5, 6,     " (11   2 )
  "100:       2,       5, 6,     " ( 5  16 )
  "101: 0,    2,       5, 6,     " (12   7 )
  "102:    1, 2,       5, 6,     " ( 8   3 )
  "103: 0, 1, 2,       5, 6,     " ( 5  29 )
  "104:          3,    5, 6,     " ( 6  22 )
  "105: 0,       3,    5, 6,     " (10   2 )
  "106:    1,    3,    5, 6,     " (12  17 )
  "107: 0, 1,    3,    5, 6,     " ( 6  27 )
  "108:       2, 3,    5, 6,     " (14   9 )
  "109: 0,    2, 3,    5, 6,     " ( 6  34 )
  "110:    1, 2, 3,    5, 6,     " ( 5  39 )
  "111: 0, 1, 2, 3,    5, 6,     " ( 2  14 )
  "112:             4, 5, 6,     " ( 5  20 )
  "113: 0,          4, 5, 6,     " (14   5 )
  "114:    1,       4, 5, 6,     " ( 9   5 )
  "115: 0, 1,       4, 5, 6,     " ( 5  32 )
  "116:       2,    4, 5, 6,     " (11  10 )
  "117: 0,    2,    4, 5, 6,     " ( 6  35 )
  "118:    1, 2,    4, 5, 6,     " ( 5  41 )
  "119: 0, 1, 2,    4, 5, 6,     " ( 2  16 )
  "120:          3, 4, 5, 6,     " (12  23 )
  "121: 0,       3, 4, 5, 6,     " ( 6  37 )
  "122:    1,    3, 4, 5, 6,     " ( 7  14 )
  "123: 0, 1,    3, 4, 5, 6,     " ( 3  16 )
  "124:       2, 3, 4, 5, 6,     " ( 6  46 )
  "125: 0,    2, 3, 4, 5, 6,     " ( 4   6 )
  "126:    1, 2, 3, 4, 5, 6,     " ( 3  21 )
  "127: 0, 1, 2, 3, 4, 5, 6,     " ( 1   8 )
  "128:                      7,  " ( 1   7 )
  "129: 0,                   7,  " ( 3   2 )
  "130:    1,                7,  " ( 4   1 )
  "131: 0, 1,                7,  " ( 6   1 )
  "132:       2,             7,  " ( 3   7 )
  "133: 0,    2,             7,  " ( 7   1 )
  "134:    1, 2,             7,  " ( 6  10 )
  "135: 0, 1, 2,             7,  " (12   0 )
  "136:          3,          7,  " ( 2   7 )
  "137: 0,       3,          7,  " ( 5   6 )
  "138:    1,    3,          7,  " ( 6  12 )
  "139: 0, 1,    3,          7,  " (11   1 )
  "140:       2, 3,          7,  " ( 5  15 )
  "141: 0,    2, 3,          7,  " ( 9   2 )
  "142:    1, 2, 3,          7,  " (14   6 )
  "143: 0, 1, 2, 3,          7,  " ( 5  27 )
  "144:             4,       7,  " ( 2   9 )
  "145: 0,          4,       7,  " ( 5   8 )
  "146:    1,       4,       7,  " ( 6  13 )
  "147: 0, 1,       4,       7,  " (14   2 )
  "148:       2,    4,       7,  " ( 6  20 )
  "149: 0,    2,    4,       7,  " (12   6 )
  "19950:    1, 2,    4,       7,  " (10   3 )
  "151: 0, 1, 2,    4,       7,  " ( 6  25 )
  "152:          3, 4,       7,  " ( 5  18 )
  "153: 0,       3, 4,       7,  " ( 8   2 )
  "154:    1,    3, 4,       7,  " (12  16 )
  "155: 0, 1,    3, 4,       7,  " ( 5  31 )
  "156:       2, 3, 4,       7,  " (11   9 )
  "157: 0,    2, 3, 4,       7,  " ( 5  34 )
  "158:    1, 2, 3, 4,       7,  " ( 6  40 )
  "159: 0, 1, 2, 3, 4,       7,  " ( 2  13 )
  "160:                5,    7,  " ( 3  11 )
  "161: 0,             5,    7,  " ( 7   2 )
  "162:    1,          5,    7,  " ( 6  14 )
  "163: 0, 1,          5,    7,  " (12   3 )
  "164:       2,       5,    7,  " ( 7   6 )
  "165: 0,    2,       5,    7,  " (13   0 )
  "166:    1, 2,       5,    7,  " (12  14 )
  "167: 0, 1, 2,       5,    7,  " ( 7   8 )
  "168:          3,    5,    7,  " ( 6  23 )
  "169: 0,       3,    5,    7,  " (12  10 )
  "170:    1,    3,    5,    7,  " (10   4 )
  "171: 0, 1,    3,    5,    7,  " ( 6  28 )
  "172:       2, 3,    5,    7,  " (12  21 )
  "173: 0,    2, 3,    5,    7,  " ( 7  10 )
  "174:    1, 2, 3,    5,    7,  " ( 6  41 )
  "175: 0, 1, 2, 3,    5,    7,  " ( 3  13 )
  "176:             4, 5,    7,  " ( 5  21 )
  "177: 0,          4, 5,    7,  " ( 9   3 )
  "178:    1,       4, 5,    7,  " (11   8 )
  "179: 0, 1,       4, 5,    7,  " ( 5  33 )
  "180:       2,    4, 5,    7,  " (12  22 )
  "181: 0,    2,    4, 5,    7,  " ( 7  11 )
  "182:    1, 2,    4, 5,    7,  " ( 6  42 )
  "183: 0, 1, 2,    4, 5,    7,  " ( 3  14 )
  "184:          3, 4, 5,    7,  " (14  11 )
  "185: 0,       3, 4, 5,    7,  " ( 5  36 )
  "186:    1,    3, 4, 5,    7,  " ( 6  44 )
  "187: 0, 1,    3, 4, 5,    7,  " ( 2  17 )
  "188:       2, 3, 4, 5,    7,  " ( 6  47 )
  "189: 0,    2, 3, 4, 5,    7,  " ( 3  18 )
  "190:    1, 2, 3, 4, 5,    7,  " ( 4   7 )
  "191: 0, 1, 2, 3, 4, 5,    7,  " ( 1   9 )
  "192:                   6, 7,  " ( 2  11 )
  "193: 0,                6, 7,  " ( 6   8 )
  "194:    1,             6, 7,  " ( 6  15 )
  "195: 0, 1,             6, 7,  " (10   0 )
  "196:       2,          6, 7,  " ( 5  17 )
  "197: 0,    2,          6, 7,  " (12   8 )
  "198:    1, 2,          6, 7,  " (11   7 )
  "199: 0, 1, 2,          6, 7,  " ( 6  26 )
  "200:          3,       6, 7,  " ( 5  19 )
  "201: 0,       3,       6, 7,  " (14   4 )
  "202:    1,    3,       6, 7,  " (12  18 )
  "203: 0, 1,    3,       6, 7,  " ( 6  29 )
  "204:       2, 3,       6, 7,  " ( 8   4 )
  "205: 0,    2, 3,       6, 7,  " ( 5  35 )
  "206:    1, 2, 3,       6, 7,  " ( 5  40 )
  "207: 0, 1, 2, 3,       6, 7,  " ( 2  15 )
  "208:             4,    6, 7,  " ( 5  22 )
  "209: 0,          4,    6, 7,  " (11   5 )
  "210:    1,       4,    6, 7,  " (12  19 )
  "211: 0, 1,       4,    6, 7,  " ( 6  30 )
  "212:       2,    4,    6, 7,  " (14  10 )
  "213: 0,    2,    4,    6, 7,  " ( 6  36 )
  "214:    1, 2,    4,    6, 7,  " ( 6  43 )
  "215: 0, 1, 2,    4,    6, 7,  " ( 4   4 )
  "216:          3, 4,    6, 7,  " ( 9   7 )
  "217: 0,       3, 4,    6, 7,  " ( 5  37 )
  "218:    1,    3, 4,    6, 7,  " ( 7  15 )
  "219: 0, 1,    3, 4,    6, 7,  " ( 3  17 )
  "220:       2, 3, 4,    6, 7,  " ( 5  44 )
  "221: 0,    2, 3, 4,    6, 7,  " ( 2  19 )
  "222:    1, 2, 3, 4,    6, 7,  " ( 3  22 )
  "223: 0, 1, 2, 3, 4,    6, 7,  " ( 1  10 )
  "224:                5, 6, 7,  " ( 5  23 )
  "225: 0,             5, 6, 7,  " (12  11 )
  "226:    1,          5, 6, 7,  " (14   8 )
  "227: 0, 1,          5, 6, 7,  " ( 6  31 )
  "228:       2,       5, 6, 7,  " ( 9   6 )
  "229: 0,    2,       5, 6, 7,  " ( 7  12 )
  "230:    1, 2,       5, 6, 7,  " ( 5  42 )
  "231: 0, 1, 2,       5, 6, 7,  " ( 3  15 )
  "232:          3,    5, 6, 7,  " (11  11 )
  "233: 0,       3,    5, 6, 7,  " ( 6  38 )
  "234:    1,    3,    5, 6, 7,  " ( 6  45 )
  "235: 0, 1,    3,    5, 6, 7,  " ( 4   5 )
  "236:       2, 3,    5, 6, 7,  " ( 5  45 )
  "237: 0,    2, 3,    5, 6, 7,  " ( 3  19 )
  "238:    1, 2, 3,    5, 6, 7,  " ( 2  21 )
  "239: 0, 1, 2, 3,    5, 6, 7,  " ( 1  11 )
  "240:             4, 5, 6, 7,  " ( 8   5 )
  "241: 0,          4, 5, 6, 7,  " ( 5  38 )
  "242:    1,       4, 5, 6, 7,  " ( 5  43 )
  "243: 0, 1,       4, 5, 6, 7,  " ( 2  18 )
  "244:       2,    4, 5, 6, 7,  " ( 5  46 )
  "245: 0,    2,    4, 5, 6, 7,  " ( 3  20 )
  "246:    1, 2,    4, 5, 6, 7,  " ( 2  22 )
  "247: 0, 1, 2,    4, 5, 6, 7,  " ( 1  12 )
  "248:          3, 4, 5, 6, 7,  " ( 5  47 )
  "249: 0,       3, 4, 5, 6, 7,  " ( 2  20 )
  "250:    1,    3, 4, 5, 6, 7,  " ( 3  23 )
  "251: 0, 1,    3, 4, 5, 6, 7,  " ( 1  13 )
  "252:       2, 3, 4, 5, 6, 7,  " ( 2  23 )
  "253: 0,    2, 3, 4, 5, 6, 7,  " ( 1  14 )
  "254:    1, 2, 3, 4, 5, 6, 7,  " ( 1  15 )
  "255: 0, 1, 2, 3, 4, 5, 6, 7,  " ( 0  -1 ))

(define-mc-table +mc-tiling-1+ (16 3)
  "tiling table for case 1

For each of the case above, the specific triangulation of the edge
intersection points is given.
When a case is ambiguous, there is an auxiliary table that contains
the face number to test and the tiling table contains the specific
triangulations depending on the results
A minus sign means to invert the result of the test."
  "  1: 0,                       " ( 0   8   3 )
  "  2:    1,                    " ( 0   1   9 )
  "  4:       2,                 " ( 1   2  10 )
  "  8:          3,              " ( 3  11   2 )
  " 16:             4,           " ( 4   7   8 )
  " 32:                5,        " ( 9   5   4 )
  " 64:                   6,     " (10   6   5 )
  "128:                      7,  " ( 7   6  11 )
  "127: 0, 1, 2, 3, 4, 5, 6,     " ( 7  11   6 )
  "191: 0, 1, 2, 3, 4, 5,    7,  " (10   5   6 )
  "223: 0, 1, 2, 3, 4,    6, 7,  " ( 9   4   5 )
  "239: 0, 1, 2, 3,    5, 6, 7,  " ( 4   8   7 )
  "247: 0, 1, 2,    4, 5, 6, 7,  " ( 3   2  11 )
  "251: 0, 1,    3, 4, 5, 6, 7,  " ( 1  10   2 )
  "253: 0,    2, 3, 4, 5, 6, 7,  " ( 0   9   1 )
  "254:    1, 2, 3, 4, 5, 6, 7,  " ( 0   3   8 ))

(define-mc-table +mc-tiling-2+ (24 6)
  "tiling table for case 2

For each of the case above, the specific triangulation of the edge
intersection points is given.
When a case is ambiguous, there is an auxiliary table that contains
the face number to test and the tiling table contains the specific
triangulations depending on the results
A minus sign means to invert the result of the test."
  "  3: 0, 1,                    " ( 1   8   3   9   8   1 )
  "  9: 0,       3,              " ( 0  11   2   8  11   0 )
  " 17: 0,          4,           " ( 4   3   0   7   3   4 )
  "  6:    1, 2,                 " ( 9   2  10   0   2   9 )
  " 34:    1,          5,        " ( 0   5   4   1   5   0 )
  " 12:       2, 3,              " ( 3  10   1  11  10   3 )
  " 68:       2,          6,     " ( 1   6   5   2   6   1 )
  "136:          3,          7,  " ( 7   2   3   6   2   7 )
  " 48:             4, 5,        " ( 9   7   8   5   7   9 )
  "144:             4,       7,  " ( 6   8   4  11   8   6 )
  " 96:                5, 6,     " (10   4   9   6   4  10 )
  "192:                   6, 7,  " (11   5  10   7   5  11 )
  " 63: 0, 1, 2, 3, 4, 5,        " (11  10   5   7  11   5 )
  "159: 0, 1, 2, 3, 4,       7,  " (10   9   4   6  10   4 )
  "111: 0, 1, 2, 3,    5, 6,     " ( 6   4   8  11   6   8 )
  "207: 0, 1, 2, 3,       6, 7,  " ( 9   8   7   5   9   7 )
  "119: 0, 1, 2,    4, 5, 6,     " ( 7   3   2   6   7   2 )
  "187: 0, 1,    3, 4, 5,    7,  " ( 1   5   6   2   1   6 )
  "243: 0, 1,       4, 5, 6, 7,  " ( 3   1  10  11   3  10 )
  "221: 0,    2, 3, 4,    6, 7,  " ( 0   4   5   1   0   5 )
  "249: 0,       3, 4, 5, 6, 7,  " ( 9  10   2   0   9   2 )
  "238:    1, 2, 3,    5, 6, 7,  " ( 4   0   3   7   4   3 )
  "246:    1, 2,    4, 5, 6, 7,  " ( 0   2  11   8   0  11 )
  "252:       2, 3, 4, 5, 6, 7,  " ( 1   3   8   9   1   8 ))

(define-mc-table +mc-test-3+ (24)
  "test table for case 3

One face to test
When the test on the specified face is positive : 4 first triangles
When the test on the specified face is negative : 2 last triangles

For each of the case above, the specific triangulation of the edge
intersection points is given.
When a case is ambiguous, there is an auxiliary table that contains
the face number to test and the tiling table contains the specific
triangulations depending on the results
A minus sign means to invert the result of the test."
  "  5: 0,    2,                 " (5)
  " 33: 0,             5,        " (1)
  "129: 0,                   7,  " (4)
  " 10:    1,    3,              " (5)
  " 18:    1,       4,           " (1)
  " 66:    1,             6,     " (2)
  " 36:       2,       5,        " (2)
  "132:       2,             7,  " (3)
  " 24:          3, 4,           " (4)
  " 72:          3,       6,     " (3)
  " 80:             4,    6,     " (6)
  "160:                5,    7,  " (6)
  " 95: 0, 1, 2, 3, 4,    6,     " (-6)
  "175: 0, 1, 2, 3,    5,    7,  " (-6)
  "183: 0, 1, 2,    4, 5,    7,  " (-3)
  "231: 0, 1, 2,       5, 6, 7,  " (-4)
  "123: 0, 1,    3, 4, 5, 6,     " (-3)
  "219: 0, 1,    3, 4,    6, 7,  " (-2)
  "189: 0,    2, 3, 4, 5,    7,  " (-2)
  "237: 0,    2, 3,    5, 6, 7,  " (-1)
  "245: 0,    2,    4, 5, 6, 7,  " (-5)
  "126:    1, 2, 3, 4, 5, 6,     " (-4)
  "222:    1, 2, 3, 4,    6, 7,  " (-1)
  "250:    1,    3, 4, 5, 6, 7,  " (-5))

(define-mc-table +mc-tiling-3.1+ (24 6)
  "tiling table for case 3.1

For each of the case above, the specific triangulation of the edge
intersection points is given.
When a case is ambiguous, there is an auxiliary table that contains
the face number to test and the tiling table contains the specific
triangulations depending on the results
A minus sign means to invert the result of the test."
  "  5: 0,    2,                 " ( 0   8   3   1   2  10 )
  " 33: 0,             5,        " ( 9   5   4   0   8   3 )
  "129: 0,                   7,  " ( 3   0   8  11   7   6 )
  " 10:    1,    3,              " ( 1   9   0   2   3  11 )
  " 18:    1,       4,           " ( 0   1   9   8   4   7 )
  " 66:    1,             6,     " ( 9   0   1   5  10   6 )
  " 36:       2,       5,        " ( 1   2  10   9   5   4 )
  "132:       2,             7,  " (10   1   2   6  11   7 )
  " 24:          3, 4,           " ( 8   4   7   3  11   2 )
  " 72:          3,       6,     " ( 2   3  11  10   6   5 )
  " 80:             4,    6,     " ( 5  10   6   4   7   8 )
  "160:                5,    7,  " ( 4   9   5   7   6  11 )
  " 95: 0, 1, 2, 3, 4,    6,     " ( 5   9   4  11   6   7 )
  "175: 0, 1, 2, 3,    5,    7,  " ( 6  10   5   8   7   4 )
  "183: 0, 1, 2,    4, 5,    7,  " (11   3   2   5   6  10 )
  "231: 0, 1, 2,       5, 6, 7,  " ( 7   4   8   2  11   3 )
  "123: 0, 1,    3, 4, 5, 6,     " ( 2   1  10   7  11   6 )
  "219: 0, 1,    3, 4,    6, 7,  " (10   2   1   4   5   9 )
  "189: 0,    2, 3, 4, 5,    7,  " ( 1   0   9   6  10   5 )
  "237: 0,    2, 3,    5, 6, 7,  " ( 9   1   0   7   4   8 )
  "245: 0,    2,    4, 5, 6, 7,  " ( 0   9   1  11   3   2 )
  "126:    1, 2, 3, 4, 5, 6,     " ( 8   0   3   6   7  11 )
  "222:    1, 2, 3, 4,    6, 7,  " ( 4   5   9   3   8   0 )
  "250:    1,    3, 4, 5, 6, 7,  " ( 3   8   0  10   2   1 ))

(define-mc-table +mc-tiling-3.2+ (24 12)
  "tiling table for case 3.2

For each of the case above, the specific triangulation of the edge
intersection points is given.
When a case is ambiguous, there is an auxiliary table that contains
the face number to test and the tiling table contains the specific
triangulations depending on the results
A minus sign means to invert the result of the test."
  "  5: 0,    2,                 " (10   3   2  10   8   3  10   1   0   8  10   0 )
  " 33: 0,             5,        " ( 3   4   8   3   5   4   3   0   9   5   3   9 )
  "129: 0,                   7,  " ( 6   8   7   6   0   8   6  11   3   0   6   3 )
  " 10:    1,    3,              " (11   0   3  11   9   0  11   2   1   9  11   1 )
  " 18:    1,       4,           " ( 7   9   4   7   1   9   7   8   0   1   7   0 )
  " 66:    1,             6,     " ( 6   1  10   6   0   1   9   0   6   9   6   5 )
  " 36:       2,       5,        " ( 4  10   5   4   2  10   4   9   1   2   4   1 )
  "132:       2,             7,  " ( 7   2  11   7   1   2   7   6  10   1   7  10 )
  " 24:          3, 4,           " ( 2   7  11   2   4   7   2   3   8   4   2   8 )
  " 72:          3,       6,     " ( 5  11   6   5   3  11   5  10   2   3   5   2 )
  " 80:             4,    6,     " ( 8   6   7   8  10   6   8   4   5  10   8   5 )
  "160:                5,    7,  " (11   5   6  11   9   5  11   7   4   9  11   4 )
  " 95: 0, 1, 2, 3, 4,    6,     " ( 6   5  11   5   9  11   4   7  11   4  11   9 )
  "175: 0, 1, 2, 3,    5,    7,  " ( 7   6   8   6  10   8   5   4   8   5   8  10 )
  "183: 0, 1, 2,    4, 5,    7,  " ( 6  11   5  11   3   5   2  10   5   2   5   3 )
  "231: 0, 1, 2,       5, 6, 7,  " (11   7   2   7   4   2   8   3   2   8   2   4 )
  "123: 0, 1,    3, 4, 5, 6,     " (11   2   7   2   1   7  10   6   7  10   7   1 )
  "219: 0, 1,    3, 4,    6, 7,  " ( 5  10   4  10   2   4   1   9   4   1   4   2 )
  "189: 0,    2, 3, 4, 5,    7,  " (10   1   6   1   0   6   6   0   9   5   6   9 )
  "237: 0,    2, 3,    5, 6, 7,  " ( 4   9   7   9   1   7   0   8   7   0   7   1 )
  "245: 0,    2,    4, 5, 6, 7,  " ( 3   0  11   0   9  11   1   2  11   1  11   9 )
  "126:    1, 2, 3, 4, 5, 6,     " ( 7   8   6   8   0   6   3  11   6   3   6   0 )
  "222:    1, 2, 3, 4,    6, 7,  " ( 8   4   3   4   5   3   9   0   3   9   3   5 )
  "250:    1,    3, 4, 5, 6, 7,  " ( 2   3  10   3   8  10   0   1  10   0  10   8 ))

(define-mc-table +mc-test-4+ (8)
  "test table for case 4

Interior to test
When the test on the interior is negative : 2 first triangles
When the test on the interior is positive : 6 last triangles

For each of the case above, the specific triangulation of the edge
intersection points is given.
When a case is ambiguous, there is an auxiliary table that contains
the face number to test and the tiling table contains the specific
triangulations depending on the results
A minus sign means to invert the result of the test."
  " 65: 0,                6,     " (7)
  "130:    1,                7,  " (7)
  " 20:       2,    4,           " (7)
  " 40:          3,    5,        " (7)
  "215: 0, 1, 2,    4,    6, 7,  " (-7)
  "235: 0, 1,    3,    5, 6, 7,  " (-7)
  "125: 0,    2, 3, 4, 5, 6,     " (-7)
  "190:    1, 2, 3, 4, 5,    7,  " (-7))

(define-mc-table +mc-tiling-4.1+ (8 6)
  "tiling table for case 4.1

For each of the case above, the specific triangulation of the edge
intersection points is given.
When a case is ambiguous, there is an auxiliary table that contains
the face number to test and the tiling table contains the specific
triangulations depending on the results
A minus sign means to invert the result of the test."
  " 65: 0,                6,     " ( 0   8   3   5  10   6 )
  "130:    1,                7,  " ( 0   1   9  11   7   6 )
  " 20:       2,    4,           " ( 1   2  10   8   4   7 )
  " 40:          3,    5,        " ( 9   5   4   2   3  11 )
  "215: 0, 1, 2,    4,    6, 7,  " ( 4   5   9  11   3   2 )
  "235: 0, 1,    3,    5, 6, 7,  " (10   2   1   7   4   8 )
  "125: 0,    2, 3, 4, 5, 6,     " ( 9   1   0   6   7  11 )
  "190:    1, 2, 3, 4, 5,    7,  " ( 3   8   0   6  10   5 ))

(define-mc-table +mc-tiling-4.2+ (8 18)
  "tiling table for case 4.2

For each of the case above, the specific triangulation of the edge
intersection points is given.
When a case is ambiguous, there is an auxiliary table that contains
the face number to test and the tiling table contains the specific
triangulations depending on the results
A minus sign means to invert the result of the test."
  " 65: 0,                6,     " ( 8   5   0   5   8   6   3   6   8   6   3  10   0  10   3  10   0   5 )
  "130:    1,                7,  " ( 9   6   1   6   9   7   0   7   9   7   0  11   1  11   0  11   1   6 )
  " 20:       2,    4,           " (10   7   2   7  10   4   1   4  10   4   1   8   2   8   1   8   2   7 )
  " 40:          3,    5,        " (11   4   3   4  11   5   2   5  11   5   2   9   3   9   2   9   3   4 )
  "215: 0, 1, 2,    4,    6, 7,  " ( 3   4  11   5  11   4  11   5   2   9   2   5   2   9   3   4   3   9 )
  "235: 0, 1,    3,    5, 6, 7,  " ( 2   7  10   4  10   7  10   4   1   8   1   4   1   8   2   7   2   8 )
  "125: 0,    2, 3, 4, 5, 6,     " ( 1   6   9   7   9   6   9   7   0  11   0   7   0  11   1   6   1  11 )
  "190:    1, 2, 3, 4, 5,    7,  " ( 0   5   8   6   8   5   8   6   3  10   3   6   3  10   0   5   0  10 ))

(define-mc-table +mc-tiling-5+ (48 9)
  "tiling table for case 5

For each of the case above, the specific triangulation of the edge
intersection points is given.
When a case is ambiguous, there is an auxiliary table that contains
the face number to test and the tiling table contains the specific
triangulations depending on the results
A minus sign means to invert the result of the test."
  "  7: 0, 1, 2,                 " ( 2   8   3   2  10   8  10   9   8 )
  " 11: 0, 1,    3,              " ( 1  11   2   1   9  11   9   8  11 )
  " 19: 0, 1,       4,           " ( 4   1   9   4   7   1   7   3   1 )
  " 35: 0, 1,          5,        " ( 8   5   4   8   3   5   3   1   5 )
  " 13: 0,    2, 3,              " ( 0  10   1   0   8  10   8  11  10 )
  " 25: 0,       3, 4,           " (11   4   7  11   2   4   2   0   4 )
  "137: 0,       3,          7,  " ( 7   0   8   7   6   0   6   2   0 )
  " 49: 0,          4, 5,        " ( 9   3   0   9   5   3   5   7   3 )
  "145: 0,          4,       7,  " ( 3   6  11   3   0   6   0   4   6 )
  " 14:    1, 2, 3,              " ( 3   9   0   3  11   9  11  10   9 )
  " 38:    1, 2,       5,        " ( 5   2  10   5   4   2   4   0   2 )
  " 70:    1, 2,          6,     " ( 9   6   5   9   0   6   0   2   6 )
  " 50:    1,       4, 5,        " ( 0   7   8   0   1   7   1   5   7 )
  " 98:    1,          5, 6,     " (10   0   1  10   6   0   6   4   0 )
  " 76:       2, 3,       6,     " ( 6   3  11   6   5   3   5   1   3 )
  "140:       2, 3,          7,  " (10   7   6  10   1   7   1   3   7 )
  "100:       2,       5, 6,     " ( 1   4   9   1   2   4   2   6   4 )
  "196:       2,          6, 7,  " (11   1   2  11   7   1   7   5   1 )
  "152:          3, 4,       7,  " ( 8   2   3   8   4   2   4   6   2 )
  "200:          3,       6, 7,  " ( 2   5  10   2   3   5   3   7   5 )
  "112:             4, 5, 6,     " ( 7  10   6   7   8  10   8   9  10 )
  "176:             4, 5,    7,  " ( 6   9   5   6  11   9  11   8   9 )
  "208:             4,    6, 7,  " ( 5   8   4   5  10   8  10  11   8 )
  "224:                5, 6, 7,  " ( 4  11   7   4   9  11   9  10  11 )
  " 31: 0, 1, 2, 3, 4,           " ( 4   7  11   4  11   9   9  11  10 )
  " 47: 0, 1, 2, 3,    5,        " ( 5   4   8   5   8  10  10   8  11 )
  " 79: 0, 1, 2, 3,       6,     " ( 6   5   9   6   9  11  11   9   8 )
  "143: 0, 1, 2, 3,          7,  " ( 7   6  10   7  10   8   8  10   9 )
  " 55: 0, 1, 2,    4, 5,        " ( 2  10   5   2   5   3   3   5   7 )
  "103: 0, 1, 2,       5, 6,     " ( 8   3   2   8   2   4   4   2   6 )
  " 59: 0, 1,    3, 4, 5,        " (11   2   1  11   1   7   7   1   5 )
  "155: 0, 1,    3, 4,       7,  " ( 1   9   4   1   4   2   2   4   6 )
  "115: 0, 1,       4, 5, 6,     " (10   6   7  10   7   1   1   7   3 )
  "179: 0, 1,       4, 5,    7,  " ( 6  11   3   6   3   5   5   3   1 )
  "157: 0,    2, 3, 4,       7,  " (10   1   0  10   0   6   6   0   4 )
  "205: 0,    2, 3,       6, 7,  " ( 0   8   7   0   7   1   1   7   5 )
  "185: 0,       3, 4, 5,    7,  " ( 9   5   6   9   6   0   0   6   2 )
  "217: 0,       3, 4,    6, 7,  " ( 5  10   2   5   2   4   4   2   0 )
  "241: 0,          4, 5, 6, 7,  " ( 3   0   9   3   9  11  11   9  10 )
  "110:    1, 2, 3,    5, 6,     " ( 3  11   6   3   6   0   0   6   4 )
  "206:    1, 2, 3,       6, 7,  " ( 9   0   3   9   3   5   5   3   7 )
  "118:    1, 2,    4, 5, 6,     " ( 7   8   0   7   0   6   6   0   2 )
  "230:    1, 2,       5, 6, 7,  " (11   7   4  11   4   2   2   4   0 )
  "242:    1,       4, 5, 6, 7,  " ( 0   1  10   0  10   8   8  10  11 )
  "220:       2, 3, 4,    6, 7,  " ( 8   4   5   8   5   3   3   5   1 )
  "236:       2, 3,    5, 6, 7,  " ( 4   9   1   4   1   7   7   1   3 )
  "244:       2,    4, 5, 6, 7,  " ( 1   2  11   1  11   9   9  11   8 )
  "248:          3, 4, 5, 6, 7,  " ( 2   3   8   2   8  10  10   8   9 ))

(define-mc-table +mc-test-6+ (48 3)
  "test table for case 6

1 face to test + eventually the interior
When the test on the specified face is positive : 5 first triangles
When the test on the specified face is negative :
- if the test on the interior is negative : 3 middle triangles
- if the test on the interior is positive : 8 last triangles
The support edge for the interior test is marked as the 3rd column.

For each of the case above, the specific triangulation of the edge
intersection points is given.
When a case is ambiguous, there is an auxiliary table that contains
the face number to test and the tiling table contains the specific
triangulations depending on the results
A minus sign means to invert the result of the test."
  " 67: 0, 1,             6,     " ( 2   7   10  )
  "131: 0, 1,                7,  " ( 4   7   11  )
  " 21: 0,    2,    4,           " ( 5   7    1  )
  " 69: 0,    2,          6,     " ( 5   7    3  )
  " 41: 0,       3,    5,        " ( 1   7    9  )
  " 73: 0,       3,       6,     " ( 3   7   10  )
  " 81: 0,          4,    6,     " ( 6   7    5  )
  " 97: 0,             5, 6,     " ( 1   7    8  )
  "193: 0,                6, 7,  " ( 4   7    8  )
  " 22:    1, 2,    4,           " ( 1   7    8  )
  "134:    1, 2,             7,  " ( 3   7   11  )
  " 42:    1,    3,    5,        " ( 5   7    2  )
  "138:    1,    3,          7,  " ( 5   7    0  )
  "146:    1,       4,       7,  " ( 1   7    9  )
  "162:    1,          5,    7,  " ( 6   7    6  )
  "194:    1,             6, 7,  " ( 2   7    9  )
  " 28:       2, 3, 4,           " ( 4   7    8  )
  " 44:       2, 3,    5,        " ( 2   7    9  )
  " 52:       2,    4, 5,        " ( 2   7   10  )
  " 84:       2,    4,    6,     " ( 6   7    7  )
  "148:       2,    4,       7,  " ( 3   7   10  )
  " 56:          3, 4, 5,        " ( 4   7   11  )
  "104:          3,    5, 6,     " ( 3   7   11  )
  "168:          3,    5,    7,  " ( 6   7    4  )
  " 87: 0, 1, 2,    4,    6,     " (-6  -7    4  )
  "151: 0, 1, 2,    4,       7,  " (-3  -7   11  )
  "199: 0, 1, 2,          6, 7,  " (-4  -7   11  )
  "107: 0, 1,    3,    5, 6,     " (-3  -7   10  )
  "171: 0, 1,    3,    5,    7,  " (-6  -7    7  )
  "203: 0, 1,    3,       6, 7,  " (-2  -7   10  )
  "211: 0, 1,       4,    6, 7,  " (-2  -7    9  )
  "227: 0, 1,          5, 6, 7,  " (-4  -7    8  )
  " 61: 0,    2, 3, 4, 5,        " (-2  -7    9  )
  " 93: 0,    2, 3, 4,    6,     " (-6  -7    6  )
  "109: 0,    2, 3,    5, 6,     " (-1  -7    9  )
  "117: 0,    2,    4, 5, 6,     " (-5  -7    0  )
  "213: 0,    2,    4,    6, 7,  " (-5  -7    2  )
  "121: 0,       3, 4, 5, 6,     " (-3  -7   11  )
  "233: 0,       3,    5, 6, 7,  " (-1  -7    8  )
  " 62:    1, 2, 3, 4, 5,        " (-4  -7    8  )
  "158:    1, 2, 3, 4,       7,  " (-1  -7    8  )
  "174:    1, 2, 3,    5,    7,  " (-6  -7    5  )
  "182:    1, 2,    4, 5,    7,  " (-3  -7   10  )
  "214:    1, 2,    4,    6, 7,  " (-1  -7    9  )
  "186:    1,    3, 4, 5,    7,  " (-5  -7    3  )
  "234:    1,    3,    5, 6, 7,  " (-5  -7    1  )
  "124:       2, 3, 4, 5, 6,     " (-4  -7   11  )
  "188:       2, 3, 4, 5,    7,  " (-2  -7   10  ))

(define-mc-table +mc-tiling-6.1.1+ (48 9)
  "tiling table for case 6.1.1

For each of the case above, the specific triangulation of the edge
intersection points is given.
When a case is ambiguous, there is an auxiliary table that contains
the face number to test and the tiling table contains the specific
triangulations depending on the results
A minus sign means to invert the result of the test."
  " 67: 0, 1,             6,     " ( 6   5  10   3   1   8   9   8   1 )
  "131: 0, 1,                7,  " (11   7   6   9   3   1   3   9   8 )
  " 21: 0,    2,    4,           " ( 1   2  10   7   0   4   0   7   3 )
  " 69: 0,    2,          6,     " ( 3   0   8   5   2   6   2   5   1 )
  " 41: 0,       3,    5,        " ( 5   4   9   2   0  11   8  11   0 )
  " 73: 0,       3,       6,     " (10   6   5   8   2   0   2   8  11 )
  " 81: 0,          4,    6,     " (10   6   5   0   4   3   7   3   4 )
  " 97: 0,             5, 6,     " ( 3   0   8   6   4  10   9  10   4 )
  "193: 0,                6, 7,  " ( 8   3   0  10   7   5   7  10  11 )
  " 22:    1, 2,    4,           " ( 8   4   7  10   0   2   0  10   9 )
  "134:    1, 2,             7,  " ( 7   6  11   0   2   9  10   9   2 )
  " 42:    1,    3,    5,        " ( 2   3  11   4   1   5   1   4   0 )
  "138:    1,    3,          7,  " ( 0   1   9   6   3   7   3   6   2 )
  "146:    1,       4,       7,  " ( 9   0   1  11   4   6   4  11   8 )
  "162:    1,          5,    7,  " (11   7   6   1   5   0   4   0   5 )
  "194:    1,             6, 7,  " ( 0   1   9   7   5  11  10  11   5 )
  " 28:       2, 3, 4,           " ( 4   7   8   1   3  10  11  10   3 )
  " 44:       2, 3,    5,        " ( 9   5   4  11   1   3   1  11  10 )
  " 52:       2,    4, 5,        " (10   1   2   8   5   7   5   8   9 )
  " 84:       2,    4,    6,     " ( 8   4   7   2   6   1   5   1   6 )
  "148:       2,    4,       7,  " ( 1   2  10   4   6   8  11   8   6 )
  " 56:          3, 4, 5,        " ( 2   3  11   5   7   9   8   9   7 )
  "104:          3,    5, 6,     " (11   2   3   9   6   4   6   9  10 )
  "168:          3,    5,    7,  " ( 9   5   4   3   7   2   6   2   7 )
  " 87: 0, 1, 2,    4,    6,     " ( 4   5   9   2   7   3   7   2   6 )
  "151: 0, 1, 2,    4,       7,  " ( 3   2  11   4   6   9  10   9   6 )
  "199: 0, 1, 2,          6, 7,  " (11   3   2   9   7   5   7   9   8 )
  "107: 0, 1,    3,    5, 6,     " (10   2   1   8   6   4   6   8  11 )
  "171: 0, 1,    3,    5,    7,  " ( 7   4   8   1   6   2   6   1   5 )
  "203: 0, 1,    3,       6, 7,  " ( 2   1  10   7   5   8   9   8   5 )
  "211: 0, 1,       4,    6, 7,  " ( 4   5   9   3   1  11  10  11   1 )
  "227: 0, 1,          5, 6, 7,  " ( 8   7   4  10   3   1   3  10  11 )
  " 61: 0,    2, 3, 4, 5,        " ( 9   1   0  11   5   7   5  11  10 )
  " 93: 0,    2, 3, 4,    6,     " ( 6   7  11   0   5   1   5   0   4 )
  "109: 0,    2, 3,    5, 6,     " ( 1   0   9   6   4  11   8  11   4 )
  "117: 0,    2,    4, 5, 6,     " ( 9   1   0   7   3   6   2   6   3 )
  "213: 0,    2,    4,    6, 7,  " (11   3   2   5   1   4   0   4   1 )
  "121: 0,       3, 4, 5, 6,     " (11   6   7   9   2   0   2   9  10 )
  "233: 0,       3,    5, 6, 7,  " ( 7   4   8   2   0  10   9  10   0 )
  " 62:    1, 2, 3, 4, 5,        " ( 0   3   8   5   7  10  11  10   7 )
  "158:    1, 2, 3, 4,       7,  " ( 8   0   3  10   4   6   4  10   9 )
  "174:    1, 2, 3,    5,    7,  " ( 5   6  10   3   4   0   4   3   7 )
  "182:    1, 2,    4, 5,    7,  " ( 5   6  10   0   2   8  11   8   2 )
  "214:    1, 2,    4,    6, 7,  " ( 9   4   5  11   0   2   0  11   8 )
  "186:    1,    3, 4, 5,    7,  " ( 8   0   3   6   2   5   1   5   2 )
  "234:    1,    3,    5, 6, 7,  " (10   2   1   4   0   7   3   7   0 )
  "124:       2, 3, 4, 5, 6,     " ( 6   7  11   1   3   9   8   9   3 )
  "188:       2, 3, 4, 5,    7,  " (10   5   6   8   1   3   1   8   9 ))

(define-mc-table +mc-tiling-6.1.2+ (48 27)
  "tiling table for case 6.1.2

For each of the case above, the specific triangulation of the edge
intersection points is given.
When a case is ambiguous, there is an auxiliary table that contains
the face number to test and the tiling table contains the specific
triangulations depending on the results
A minus sign means to invert the result of the test."
  " 67: 0, 1,             6,     " ( 1  12   3    12  10   3     6   3  10     3   6   8     5   8   6     8   5  12    12   9   8     1   9  12    12   5  10  )
  "131: 0, 1,                7,  " ( 1  12   3     1  11  12    11   1   6     9   6   1     6   9   7    12   7   9     9   8  12    12   8   3    11   7  12  )
  " 21: 0,    2,    4,           " ( 4  12   0     4   1  12     1   4  10     7  10   4    10   7   2    12   2   7     7   3  12    12   3   0     1   2  12  )
  " 69: 0,    2,          6,     " ( 6  12   2     6   3  12     3   6   8     5   8   6     8   5   0    12   0   5     5   1  12    12   1   2     3   0  12  )
  " 41: 0,       3,    5,        " ( 0  12   2    12   9   2     5   2   9     2   5  11     4  11   5    11   4  12    12   8  11     0   8  12    12   4   9  )
  " 73: 0,       3,       6,     " ( 0  12   2     0  10  12    10   0   5     8   5   0     5   8   6    12   6   8     8  11  12    12  11   2    10   6  12  )
  " 81: 0,          4,    6,     " ( 4  12   0    12   5   0    10   0   5     0  10   3     6   3  10     3   6  12    12   7   3     4   7  12    12   6   5  )
  " 97: 0,             5, 6,     " ( 4  12   6    12   8   6     3   6   8     6   3  10     0  10   3    10   0  12    12   9  10     4   9  12    12   0   8  )
  "193: 0,                6, 7,  " ( 5  12   7     5   8  12     8   5   0    10   0   5     0  10   3    12   3  10    10  11  12    12  11   7     8   3  12  )
  " 22:    1, 2,    4,           " ( 2  12   0     2   8  12     8   2   7    10   7   2     7  10   4    12   4  10    10   9  12    12   9   0     8   4  12  )
  "134:    1, 2,             7,  " ( 2  12   0    12  11   0     7   0  11     0   7   9     6   9   7     9   6  12    12  10   9     2  10  12    12   6  11  )
  " 42:    1,    3,    5,        " ( 5  12   1     5   2  12     2   5  11     4  11   5    11   4   3    12   3   4     4   0  12    12   0   1     2   3  12  )
  "138:    1,    3,          7,  " ( 7  12   3     7   0  12     0   7   9     6   9   7     9   6   1    12   1   6     6   2  12    12   2   3     0   1  12  )
  "146:    1,       4,       7,  " ( 6  12   4     6   9  12     9   6   1    11   1   6     1  11   0    12   0  11    11   8  12    12   8   4     9   0  12  )
  "162:    1,          5,    7,  " ( 5  12   1    12   6   1    11   1   6     1  11   0     7   0  11     0   7  12    12   4   0     5   4  12    12   7   6  )
  "194:    1,             6, 7,  " ( 5  12   7    12   9   7     0   7   9     7   0  11     1  11   0    11   1  12    12  10  11     5  10  12    12   1   9  )
  " 28:       2, 3, 4,           " ( 3  12   1    12   8   1     4   1   8     1   4  10     7  10   4    10   7  12    12  11  10     3  11  12    12   7   8  )
  " 44:       2, 3,    5,        " ( 3  12   1     3   9  12     9   3   4    11   4   3     4  11   5    12   5  11    11  10  12    12  10   1     9   5  12  )
  " 52:       2,    4, 5,        " ( 7  12   5     7  10  12    10   7   2     8   2   7     2   8   1    12   1   8     8   9  12    12   9   5    10   1  12  )
  " 84:       2,    4,    6,     " ( 6  12   2    12   7   2     8   2   7     2   8   1     4   1   8     1   4  12    12   5   1     6   5  12    12   4   7  )
  "148:       2,    4,       7,  " ( 6  12   4    12  10   4     1   4  10     4   1   8     2   8   1     8   2  12    12  11   8     6  11  12    12   2  10  )
  " 56:          3, 4, 5,        " ( 7  12   5    12  11   5     2   5  11     5   2   9     3   9   2     9   3  12    12   8   9     7   8  12    12   3  11  )
  "104:          3,    5, 6,     " ( 4  12   6     4  11  12    11   4   3     9   3   4     3   9   2    12   2   9     9  10  12    12  10   6    11   2  12  )
  "168:          3,    5,    7,  " ( 7  12   3    12   4   3     9   3   4     3   9   2     5   2   9     2   5  12    12   6   2     7   6  12    12   5   4  )
  " 87: 0, 1, 2,    4,    6,     " ( 3  12   7     3   4  12     4   3   9     2   9   3     9   2   5    12   5   2     2   6  12    12   6   7     4   5  12  )
  "151: 0, 1, 2,    4,       7,  " ( 6  12   4    12  11   4     3   4  11     4   3   9     2   9   3     9   2  12    12  10   9     6  10  12    12   2  11  )
  "199: 0, 1, 2,          6, 7,  " ( 5  12   7     5  11  12    11   5   2     9   2   5     2   9   3    12   3   9     9   8  12    12   8   7    11   3  12  )
  "107: 0, 1,    3,    5, 6,     " ( 4  12   6     4  10  12    10   4   1     8   1   4     1   8   2    12   2   8     8  11  12    12  11   6    10   2  12  )
  "171: 0, 1,    3,    5,    7,  " ( 2  12   6     2   7  12     7   2   8     1   8   2     8   1   4    12   4   1     1   5  12    12   5   6     7   4  12  )
  "203: 0, 1,    3,       6, 7,  " ( 5  12   7    12  10   7     2   7  10     7   2   8     1   8   2     8   1  12    12   9   8     5   9  12    12   1  10  )
  "211: 0, 1,       4,    6, 7,  " ( 1  12   3    12   9   3     4   3   9     3   4  11     5  11   4    11   5  12    12  10  11     1  10  12    12   5   9  )
  "227: 0, 1,          5, 6, 7,  " ( 1  12   3     1   8  12     8   1   4    10   4   1     4  10   7    12   7  10    10  11  12    12  11   3     8   7  12  )
  " 61: 0,    2, 3, 4, 5,        " ( 7  12   5     7   9  12     9   7   0    11   0   7     0  11   1    12   1  11    11  10  12    12  10   5     9   1  12  )
  " 93: 0,    2, 3, 4,    6,     " ( 1  12   5     1   6  12     6   1  11     0  11   1    11   0   7    12   7   0     0   4  12    12   4   5     6   7  12  )
  "109: 0,    2, 3,    5, 6,     " ( 4  12   6    12   9   6     1   6   9     6   1  11     0  11   1    11   0  12    12   8  11     4   8  12    12   0   9  )
  "117: 0,    2,    4, 5, 6,     " ( 3  12   7    12   0   7     9   7   0     7   9   6     1   6   9     6   1  12    12   2   6     3   2  12    12   1   0  )
  "213: 0,    2,    4,    6, 7,  " ( 1  12   5    12   2   5    11   5   2     5  11   4     3   4  11     4   3  12    12   0   4     1   0  12    12   3   2  )
  "121: 0,       3, 4, 5, 6,     " ( 0  12   2     0  11  12    11   0   7     9   7   0     7   9   6    12   6   9     9  10  12    12  10   2    11   6  12  )
  "233: 0,       3,    5, 6, 7,  " ( 0  12   2    12   8   2     7   2   8     2   7  10     4  10   7    10   4  12    12   9  10     0   9  12    12   4   8  )
  " 62:    1, 2, 3, 4, 5,        " ( 7  12   5    12   8   5     0   5   8     5   0  10     3  10   0    10   3  12    12  11  10     7  11  12    12   3   8  )
  "158:    1, 2, 3, 4,       7,  " ( 6  12   4     6   8  12     8   6   3    10   3   6     3  10   0    12   0  10    10   9  12    12   9   4     8   0  12  )
  "174:    1, 2, 3,    5,    7,  " ( 0  12   4     0   5  12     5   0  10     3  10   0    10   3   6    12   6   3     3   7  12    12   7   4     5   6  12  )
  "182:    1, 2,    4, 5,    7,  " ( 2  12   0    12  10   0     5   0  10     0   5   8     6   8   5     8   6  12    12  11   8     2  11  12    12   6  10  )
  "214:    1, 2,    4,    6, 7,  " ( 2  12   0     2   9  12     9   2   5    11   5   2     5  11   4    12   4  11    11   8  12    12   8   0     9   4  12  )
  "186:    1,    3, 4, 5,    7,  " ( 2  12   6    12   3   6     8   6   3     6   8   5     0   5   8     5   0  12    12   1   5     2   1  12    12   0   3  )
  "234:    1,    3,    5, 6, 7,  " ( 0  12   4    12   1   4    10   4   1     4  10   7     2   7  10     7   2  12    12   3   7     0   3  12    12   2   1  )
  "124:       2, 3, 4, 5, 6,     " ( 3  12   1    12  11   1     6   1  11     1   6   9     7   9   6     9   7  12    12   8   9     3   8  12    12   7  11  )
  "188:       2, 3, 4, 5,    7,  " ( 3  12   1     3  10  12    10   3   6     8   6   3     6   8   5    12   5   8     8   9  12    12   9   1    10   5  12  ))

(define-mc-table +mc-tiling-6.2+ (48 15)
  "tiling table for case 6.2

For each of the case above, the specific triangulation of the edge
intersection points is given.
When a case is ambiguous, there is an auxiliary table that contains
the face number to test and the tiling table contains the specific
triangulations depending on the results
A minus sign means to invert the result of the test."
  " 67: 0, 1,             6,     " ( 1  10   3   6   3  10   3   6   8   5   8   6   8   5   9 )
  "131: 0, 1,                7,  " ( 1  11   3  11   1   6   9   6   1   6   9   7   8   7   9 )
  " 21: 0,    2,    4,           " ( 4   1   0   1   4  10   7  10   4  10   7   2   3   2   7 )
  " 69: 0,    2,          6,     " ( 6   3   2   3   6   8   5   8   6   8   5   0   1   0   5 )
  " 41: 0,       3,    5,        " ( 0   9   2   5   2   9   2   5  11   4  11   5  11   4   8 )
  " 73: 0,       3,       6,     " ( 0  10   2  10   0   5   8   5   0   5   8   6  11   6   8 )
  " 81: 0,          4,    6,     " ( 4   5   0  10   0   5   0  10   3   6   3  10   3   6   7 )
  " 97: 0,             5, 6,     " ( 4   8   6   3   6   8   6   3  10   0  10   3  10   0   9 )
  "193: 0,                6, 7,  " ( 5   8   7   8   5   0  10   0   5   0  10   3  11   3  10 )
  " 22:    1, 2,    4,           " ( 2   8   0   8   2   7  10   7   2   7  10   4   9   4  10 )
  "134:    1, 2,             7,  " ( 2  11   0   7   0  11   0   7   9   6   9   7   9   6  10 )
  " 42:    1,    3,    5,        " ( 5   2   1   2   5  11   4  11   5  11   4   3   0   3   4 )
  "138:    1,    3,          7,  " ( 7   0   3   0   7   9   6   9   7   9   6   1   2   1   6 )
  "146:    1,       4,       7,  " ( 6   9   4   9   6   1  11   1   6   1  11   0   8   0  11 )
  "162:    1,          5,    7,  " ( 5   6   1  11   1   6   1  11   0   7   0  11   0   7   4 )
  "194:    1,             6, 7,  " ( 5   9   7   0   7   9   7   0  11   1  11   0  11   1  10 )
  " 28:       2, 3, 4,           " ( 3   8   1   4   1   8   1   4  10   7  10   4  10   7  11 )
  " 44:       2, 3,    5,        " ( 3   9   1   9   3   4  11   4   3   4  11   5  10   5  11 )
  " 52:       2,    4, 5,        " ( 7  10   5  10   7   2   8   2   7   2   8   1   9   1   8 )
  " 84:       2,    4,    6,     " ( 6   7   2   8   2   7   2   8   1   4   1   8   1   4   5 )
  "148:       2,    4,       7,  " ( 6  10   4   1   4  10   4   1   8   2   8   1   8   2  11 )
  " 56:          3, 4, 5,        " ( 7  11   5   2   5  11   5   2   9   3   9   2   9   3   8 )
  "104:          3,    5, 6,     " ( 4  11   6  11   4   3   9   3   4   3   9   2  10   2   9 )
  "168:          3,    5,    7,  " ( 7   4   3   9   3   4   3   9   2   5   2   9   2   5   6 )
  " 87: 0, 1, 2,    4,    6,     " ( 3   4   7   4   3   9   2   9   3   9   2   5   6   5   2 )
  "151: 0, 1, 2,    4,       7,  " ( 6  11   4   3   4  11   4   3   9   2   9   3   9   2  10 )
  "199: 0, 1, 2,          6, 7,  " ( 5  11   7  11   5   2   9   2   5   2   9   3   8   3   9 )
  "107: 0, 1,    3,    5, 6,     " ( 4  10   6  10   4   1   8   1   4   1   8   2  11   2   8 )
  "171: 0, 1,    3,    5,    7,  " ( 2   7   6   7   2   8   1   8   2   8   1   4   5   4   1 )
  "203: 0, 1,    3,       6, 7,  " ( 5  10   7   2   7  10   7   2   8   1   8   2   8   1   9 )
  "211: 0, 1,       4,    6, 7,  " ( 1   9   3   4   3   9   3   4  11   5  11   4  11   5  10 )
  "227: 0, 1,          5, 6, 7,  " ( 1   8   3   8   1   4  10   4   1   4  10   7  11   7  10 )
  " 61: 0,    2, 3, 4, 5,        " ( 7   9   5   9   7   0  11   0   7   0  11   1  10   1  11 )
  " 93: 0,    2, 3, 4,    6,     " ( 1   6   5   6   1  11   0  11   1  11   0   7   4   7   0 )
  "109: 0,    2, 3,    5, 6,     " ( 4   9   6   1   6   9   6   1  11   0  11   1  11   0   8 )
  "117: 0,    2,    4, 5, 6,     " ( 3   0   7   9   7   0   7   9   6   1   6   9   6   1   2 )
  "213: 0,    2,    4,    6, 7,  " ( 1   2   5  11   5   2   5  11   4   3   4  11   4   3   0 )
  "121: 0,       3, 4, 5, 6,     " ( 0  11   2  11   0   7   9   7   0   7   9   6  10   6   9 )
  "233: 0,       3,    5, 6, 7,  " ( 0   8   2   7   2   8   2   7  10   4  10   7  10   4   9 )
  " 62:    1, 2, 3, 4, 5,        " ( 7   8   5   0   5   8   5   0  10   3  10   0  10   3  11 )
  "158:    1, 2, 3, 4,       7,  " ( 6   8   4   8   6   3  10   3   6   3  10   0   9   0  10 )
  "174:    1, 2, 3,    5,    7,  " ( 0   5   4   5   0  10   3  10   0  10   3   6   7   6   3 )
  "182:    1, 2,    4, 5,    7,  " ( 2  10   0   5   0  10   0   5   8   6   8   5   8   6  11 )
  "214:    1, 2,    4,    6, 7,  " ( 2   9   0   9   2   5  11   5   2   5  11   4   8   4  11 )
  "186:    1,    3, 4, 5,    7,  " ( 2   3   6   8   6   3   6   8   5   0   5   8   5   0   1 )
  "234:    1,    3,    5, 6, 7,  " ( 0   1   4  10   4   1   4  10   7   2   7  10   7   2   3 )
  "124:       2, 3, 4, 5, 6,     " ( 3  11   1   6   1  11   1   6   9   7   9   6   9   7   8 )
  "188:       2, 3, 4, 5,    7,  " ( 3  10   1  10   3   6   8   6   3   6   8   5   9   5   8 ))

(define-mc-table +mc-test-7+ (16 5)
  "test table for case 7

3 faces to test + eventually the interior
When the tests on the 3 specified faces are positive :
- if the test on the interior is positive : 5 first triangles
- if the test on the interior is negative : 9 next triangles
When the tests on the first  and the second specified faces are positive : 9 next triangles
When the tests on the first  and the third  specified faces are positive : 9 next triangles
When the tests on the second and the third  specified faces are positive : 9 next triangles
When the test on the first  specified face is positive : 5 next triangles
When the test on the second specified face is positive : 5 next triangles
When the test on the third  specified face is positive : 5 next triangles
When the tests on the 3 specified faces are negative : 3 last triangles
The support edge for the interior test is marked as the 5th column.

For each of the case above, the specific triangulation of the edge
intersection points is given.
When a case is ambiguous, there is an auxiliary table that contains
the face number to test and the tiling table contains the specific
triangulations depending on the results
A minus sign means to invert the result of the test."
  " 37: 0,    2,       5,        " ( 1   2   5   7    1 )
  "133: 0,    2,             7,  " ( 3   4   5   7    3 )
  "161: 0,             5,    7,  " ( 4   1   6   7    4 )
  " 26:    1,    3, 4,           " ( 4   1   5   7    0 )
  " 74:    1,    3,       6,     " ( 2   3   5   7    2 )
  " 82:    1,       4,    6,     " ( 1   2   6   7    5 )
  "164:       2,       5,    7,  " ( 2   3   6   7    6 )
  " 88:          3, 4,    6,     " ( 3   4   6   7    7 )
  "167: 0, 1, 2,       5,    7,  " (-3  -4  -6  -7    7 )
  " 91: 0, 1,    3, 4,    6,     " (-2  -3  -6  -7    6 )
  "173: 0,    2, 3,    5,    7,  " (-1  -2  -6  -7    5 )
  "181: 0,    2,    4, 5,    7,  " (-2  -3  -5  -7    2 )
  "229: 0,    2,       5, 6, 7,  " (-4  -1  -5  -7    0 )
  " 94:    1, 2, 3, 4,    6,     " (-4  -1  -6  -7    4 )
  "122:    1,    3, 4, 5, 6,     " (-3  -4  -5  -7    3 )
  "218:    1,    3, 4,    6, 7,  " (-1  -2  -5  -7    1 ))

(define-mc-table +mc-tiling-7.1+ (16 9)
  "tiling table for case 7.1

For each of the case above, the specific triangulation of the edge
intersection points is given.
When a case is ambiguous, there is an auxiliary table that contains
the face number to test and the tiling table contains the specific
triangulations depending on the results
A minus sign means to invert the result of the test."
  " 37: 0,    2,       5,        " ( 9   5   4  10   1   2   8   3   0 )
  "133: 0,    2,             7,  " (11   7   6   8   3   0  10   1   2 )
  "161: 0,             5,    7,  " ( 3   0   8   5   4   9   7   6  11 )
  " 26:    1,    3, 4,           " ( 8   4   7   9   0   1  11   2   3 )
  " 74:    1,    3,       6,     " (10   6   5  11   2   3   9   0   1 )
  " 82:    1,       4,    6,     " ( 0   1   9   6   5  10   4   7   8 )
  "164:       2,       5,    7,  " ( 1   2  10   7   6  11   5   4   9 )
  " 88:          3, 4,    6,     " ( 2   3  11   4   7   8   6   5  10 )
  "167: 0, 1, 2,       5,    7,  " (11   3   2   8   7   4  10   5   6 )
  " 91: 0, 1,    3, 4,    6,     " (10   2   1  11   6   7   9   4   5 )
  "173: 0,    2, 3,    5,    7,  " ( 9   1   0  10   5   6   8   7   4 )
  "181: 0,    2,    4, 5,    7,  " ( 5   6  10   3   2  11   1   0   9 )
  "229: 0,    2,       5, 6, 7,  " ( 7   4   8   1   0   9   3   2  11 )
  " 94:    1, 2, 3, 4,    6,     " ( 8   0   3   9   4   5  11   6   7 )
  "122:    1,    3, 4, 5, 6,     " ( 6   7  11   0   3   8   2   1  10 )
  "218:    1,    3, 4,    6, 7,  " ( 4   5   9   2   1  10   0   3   8 ))

(define-mc-table +mc-tiling-7.2+ (16 3 15)
  "tiling table for case 7.2

For each of the case above, the specific triangulation of the edge
intersection points is given.
When a case is ambiguous, there is an auxiliary table that contains
the face number to test and the tiling table contains the specific
triangulations depending on the results
A minus sign means to invert the result of the test."
  " 37: 0,    2,       5,        " ()
  "1,0 " ( 1   2  10   3   4   8   4   3   5   0   5   3   5   0   9 )
  "0,1 " ( 3   0   8   9   1   4   2   4   1   4   2   5  10   5   2 )
  "1,1 " ( 9   5   4   0  10   1  10   0   8  10   8   2   3   2   8 )
  "133: 0,    2,             7,  " ()
  "1,0 " ( 3   0   8   1   6  10   6   1   7   2   7   1   7   2  11 )
  "0,1 " ( 1   2  10  11   3   6   0   6   3   6   0   7   8   7   0 )
  "1,1 " (11   7   6   2   8   3   8   2  10   8  10   0   1   0  10 )
  "161: 0,             5,    7,  " ()
  "1,0 " ( 9   5   4  11   3   6   0   6   3   6   0   7   8   7   0 )
  "0,1 " (11   7   6   3   4   8   4   3   5   0   5   3   5   0   9 )
  "1,1 " ( 3   0   8   4   9   7  11   7   9   5  11   9  11   5   6 )
  " 26:    1,    3, 4,           " ()
  "1,0 " ( 0   1   9   2   7  11   7   2   4   3   4   2   4   3   8 )
  "0,1 " ( 2   3  11   8   0   7   1   7   0   7   1   4   9   4   1 )
  "1,1 " ( 8   4   7   3   9   0   9   3  11   9  11   1   2   1  11 )
  " 74:    1,    3,       6,     " ()
  "1,0 " ( 2   3  11   0   5   9   5   0   6   1   6   0   6   1  10 )
  "0,1 " ( 0   1   9  10   2   5   3   5   2   5   3   6  11   6   3 )
  "1,1 " ( 6   5  10   1  11   2  11   1   9  11   9   3   0   3   9 )
  " 82:    1,       4,    6,     " ()
  "1,0 " ( 6   5  10   8   0   7   1   7   0   7   1   4   9   4   1 )
  "0,1 " ( 8   4   7   0   5   9   5   0   6   1   6   0   6   1  10 )
  "1,1 " ( 0   1   9   5  10   4   8   4  10   6   8  10   8   6   7 )
  "164:       2,       5,    7,  " ()
  "1,0 " (11   7   6   9   1   4   2   4   1   4   2   5  10   5   2 )
  "0,1 " ( 9   5   4   1   6  10   6   1   7   2   7   1   7   2  11 )
  "1,1 " ( 1   2  10   6  11   5   9   5  11   7   9  11   9   7   4 )
  " 88:          3, 4,    6,     " ()
  "1,0 " ( 8   4   7  10   2   5   3   5   2   5   3   6  11   6   3 )
  "0,1 " ( 6   5  10   2   7  11   7   2   4   3   4   2   4   3   8 )
  "1,1 " ( 2   3  11   7   8   6  10   6   8   4  10   8  10   4   5 )
  "167: 0, 1, 2,       5,    7,  " ()
  "1,0 " ( 7   4   8   5   2  10   2   5   3   6   3   5   3   6  11 )
  "0,1 " (10   5   6  11   7   2   4   2   7   2   4   3   8   3   4 )
  "1,1 " (11   3   2   6   8   7   8   6  10   8  10   4   5   4  10 )
  " 91: 0, 1,    3, 4,    6,     " ()
  "1,0 " ( 6   7  11   4   1   9   1   4   2   5   2   4   2   5  10 )
  "0,1 " ( 4   5   9  10   6   1   7   1   6   1   7   2  11   2   7 )
  "1,1 " (10   2   1   5  11   6  11   5   9  11   9   7   4   7   9 )
  "173: 0,    2, 3,    5,    7,  " ()
  "1,0 " (10   5   6   7   0   8   0   7   1   4   1   7   1   4   9 )
  "0,1 " ( 7   4   8   9   5   0   6   0   5   0   6   1  10   1   6 )
  "1,1 " ( 9   1   0   4  10   5  10   4   8  10   8   6   7   6   8 )
  "181: 0,    2,    4, 5,    7,  " ()
  "1,0 " (11   3   2   9   5   0   6   0   5   0   6   1  10   1   6 )
  "0,1 " ( 9   1   0   5   2  10   2   5   3   6   3   5   3   6  11 )
  "1,1 " (10   5   6   2  11   1   9   1  11   3   9  11   9   3   0 )
  "229: 0,    2,       5, 6, 7,  " ()
  "1,0 " ( 9   1   0  11   7   2   4   2   7   2   4   3   8   3   4 )
  "0,1 " (11   3   2   7   0   8   0   7   1   4   1   7   1   4   9 )
  "1,1 " ( 7   4   8   0   9   3  11   3   9   1  11   9  11   1   2 )
  " 94:    1, 2, 3, 4,    6,     " ()
  "1,0 " ( 4   5   9   6   3  11   3   6   0   7   0   6   0   7   8 )
  "0,1 " ( 6   7  11   8   4   3   5   3   4   3   5   0   9   0   5 )
  "1,1 " ( 8   0   3   7   9   4   9   7  11   9  11   5   6   5  11 )
  "122:    1,    3, 4, 5, 6,     " ()
  "1,0 " ( 8   0   3  10   6   1   7   1   6   1   7   2  11   2   7 )
  "0,1 " (10   2   1   6   3  11   3   6   0   7   0   6   0   7   8 )
  "1,1 " ( 6   7  11   3   8   2  10   2   8   0  10   8  10   0   1 )
  "218:    1,    3, 4,    6, 7,  " ()
  "1,0 " (10   2   1   8   4   3   5   3   4   3   5   0   9   0   5 )
  "0,1 " ( 8   0   3   4   1   9   1   4   2   5   2   4   2   5  10 )
  "1,1 " ( 4   5   9   1  10   0   8   0  10   2   8  10   8   2   3   ))

(define-mc-table +mc-tiling-7.3+ (16 3 27)
  "tiling table for case 7.3

For each of the case above, the specific triangulation of the edge
intersection points is given.
When a case is ambiguous, there is an auxiliary table that contains
the face number to test and the tiling table contains the specific
triangulations depending on the results
A minus sign means to invert the result of the test."
  " 37: 0,    2,       5,        " ()
  "1,0 " (12   2  10  12  10   5  12   5   4  12   4   8  12   8   3  12   3   0  12   0   9  12   9   1  12   1   2 )
  "0,1 " (12   5   4  12   4   8  12   8   3  12   3   2  12   2  10  12  10   1  12   1   0  12   0   9  12   9   5 )
  "1,1 " ( 5   4  12  10   5  12   2  10  12   3   2  12   8   3  12   0   8  12   1   0  12   9   1  12   4   9  12 )
  "133: 0,    2,             7,  " ()
  "1,0 " (12   0   8  12   8   7  12   7   6  12   6  10  12  10   1  12   1   2  12   2  11  12  11   3  12   3   0 )
  "0,1 " (12   7   6  12   6  10  12  10   1  12   1   0  12   0   8  12   8   3  12   3   2  12   2  11  12  11   7 )
  "1,1 " ( 7   6  12   8   7  12   0   8  12   1   0  12  10   1  12   2  10  12   3   2  12  11   3  12   6  11  12 )
  "161: 0,             5,    7,  " ()
  "1,0 " ( 9   5  12   0   9  12   3   0  12  11   3  12   6  11  12   7   6  12   8   7  12   4   8  12   5   4  12 )
  "0,1 " ( 3   0  12  11   3  12   6  11  12   5   6  12   9   5  12   4   9  12   7   4  12   8   7  12   0   8  12 )
  "1,1 " (12   3   0  12   0   9  12   9   5  12   5   6  12   6  11  12  11   7  12   7   4  12   4   8  12   8   3 )
  " 26:    1,    3, 4,           " ()
  "1,0 " (12   1   9  12   9   4  12   4   7  12   7  11  12  11   2  12   2   3  12   3   8  12   8   0  12   0   1 )
  "0,1 " (12   4   7  12   7  11  12  11   2  12   2   1  12   1   9  12   9   0  12   0   3  12   3   8  12   8   4 )
  "1,1 " ( 4   7  12   9   4  12   1   9  12   2   1  12  11   2  12   3  11  12   0   3  12   8   0  12   7   8  12 )
  " 74:    1,    3,       6,     " ()
  "1,0 " (12   3  11  12  11   6  12   6   5  12   5   9  12   9   0  12   0   1  12   1  10  12  10   2  12   2   3 )
  "0,1 " (12   6   5  12   5   9  12   9   0  12   0   3  12   3  11  12  11   2  12   2   1  12   1  10  12  10   6 )
  "1,1 " ( 6   5  12  11   6  12   3  11  12   0   3  12   9   0  12   1   9  12   2   1  12  10   2  12   5  10  12 )
  " 82:    1,       4,    6,     " ()
  "1,0 " (10   6  12   1  10  12   0   1  12   8   0  12   7   8  12   4   7  12   9   4  12   5   9  12   6   5  12 )
  "0,1 " ( 0   1  12   8   0  12   7   8  12   6   7  12  10   6  12   5  10  12   4   5  12   9   4  12   1   9  12 )
  "1,1 " (12   0   1  12   1  10  12  10   6  12   6   7  12   7   8  12   8   4  12   4   5  12   5   9  12   9   0 )
  "164:       2,       5,    7,  " ()
  "1,0 " (11   7  12   2  11  12   1   2  12   9   1  12   4   9  12   5   4  12  10   5  12   6  10  12   7   6  12 )
  "0,1 " ( 1   2  12   9   1  12   4   9  12   7   4  12  11   7  12   6  11  12   5   6  12  10   5  12   2  10  12 )
  "1,1 " (12   1   2  12   2  11  12  11   7  12   7   4  12   4   9  12   9   5  12   5   6  12   6  10  12  10   1 )
  " 88:          3, 4,    6,     " ()
  "1,0 " ( 8   4  12   3   8  12   2   3  12  10   2  12   5  10  12   6   5  12  11   6  12   7  11  12   4   7  12 )
  "0,1 " ( 2   3  12  10   2  12   5  10  12   4   5  12   8   4  12   7   8  12   6   7  12  11   6  12   3  11  12 )
  "1,1 " (12   2   3  12   3   8  12   8   4  12   4   5  12   5  10  12  10   6  12   6   7  12   7  11  12  11   2 )
  "167: 0, 1, 2,       5,    7,  " ()
  "1,0 " (12   4   8  12   8   3  12   3   2  12   2  10  12  10   5  12   5   6  12   6  11  12  11   7  12   7   4 )
  "0,1 " (12   3   2  12   2  10  12  10   5  12   5   4  12   4   8  12   8   7  12   7   6  12   6  11  12  11   3 )
  "1,1 " ( 3   2  12   8   3  12   4   8  12   5   4  12  10   5  12   6  10  12   7   6  12  11   7  12   2  11  12 )
  " 91: 0, 1,    3, 4,    6,     " ()
  "1,0 " (12   7  11  12  11   2  12   2   1  12   1   9  12   9   4  12   4   5  12   5  10  12  10   6  12   6   7 )
  "0,1 " (12   2   1  12   1   9  12   9   4  12   4   7  12   7  11  12  11   6  12   6   5  12   5  10  12  10   2 )
  "1,1 " ( 2   1  12  11   2  12   7  11  12   4   7  12   9   4  12   5   9  12   6   5  12  10   6  12   1  10  12 )
  "173: 0,    2, 3,    5,    7,  " ()
  "1,0 " (12   6  10  12  10   1  12   1   0  12   0   8  12   8   7  12   7   4  12   4   9  12   9   5  12   5   6 )
  "0,1 " (12   1   0  12   0   8  12   8   7  12   7   6  12   6  10  12  10   5  12   5   4  12   4   9  12   9   1 )
  "1,1 " ( 1   0  12  10   1  12   6  10  12   7   6  12   8   7  12   4   8  12   5   4  12   9   5  12   0   9  12 )
  "181: 0,    2,    4, 5,    7,  " ()
  "1,0 " (11   3  12   6  11  12   5   6  12   9   5  12   0   9  12   1   0  12  10   1  12   2  10  12   3   2  12 )
  "0,1 " ( 5   6  12   9   5  12   0   9  12   3   0  12  11   3  12   2  11  12   1   2  12  10   1  12   6  10  12 )
  "1,1 " (12   5   6  12   6  11  12  11   3  12   3   0  12   0   9  12   9   1  12   1   2  12   2  10  12  10   5 )
  "229: 0,    2,       5, 6, 7,  " ()
  "1,0 " ( 9   1  12   4   9  12   7   4  12  11   7  12   2  11  12   3   2  12   8   3  12   0   8  12   1   0  12 )
  "0,1 " ( 7   4  12  11   7  12   2  11  12   1   2  12   9   1  12   0   9  12   3   0  12   8   3  12   4   8  12 )
  "1,1 " (12   7   4  12   4   9  12   9   1  12   1   2  12   2  11  12  11   3  12   3   0  12   0   8  12   8   7 )
  " 94:    1, 2, 3, 4,    6,     " ()
  "1,0 " (12   5   9  12   9   0  12   0   3  12   3  11  12  11   6  12   6   7  12   7   8  12   8   4  12   4   5 )
  "0,1 " (12   0   3  12   3  11  12  11   6  12   6   5  12   5   9  12   9   4  12   4   7  12   7   8  12   8   0 )
  "1,1 " ( 0   3  12   9   0  12   5   9  12   6   5  12  11   6  12   7  11  12   4   7  12   8   4  12   3   8  12 )
  "122:    1,    3, 4, 5, 6,     " ()
  "1,0 " ( 8   0  12   7   8  12   6   7  12  10   6  12   1  10  12   2   1  12  11   2  12   3  11  12   0   3  12 )
  "0,1 " ( 6   7  12  10   6  12   1  10  12   0   1  12   8   0  12   3   8  12   2   3  12  11   2  12   7  11  12 )
  "1,1 " (12   6   7  12   7   8  12   8   0  12   0   1  12   1  10  12  10   2  12   2   3  12   3  11  12  11   6 )
  "218:    1,    3, 4,    6, 7,  " ()
  "1,0 " (10   2  12   5  10  12   4   5  12   8   4  12   3   8  12   0   3  12   9   0  12   1   9  12   2   1  12 )
  "0,1 " ( 4   5  12   8   4  12   3   8  12   2   3  12  10   2  12   1  10  12   0   1  12   9   0  12   5   9  12 )
  "1,1 " (12   4   5  12   5  10  12  10   2  12   2   3  12   3   8  12   8   0  12   0   1  12   1   9  12   9   4   ))

(define-mc-table +mc-tiling-7.4.1+ (16 15)
  "tiling table for case 7.4.1

For each of the case above, the specific triangulation of the edge
intersection points is given.
When a case is ambiguous, there is an auxiliary table that contains
the face number to test and the tiling table contains the specific
triangulations depending on the results
A minus sign means to invert the result of the test."
  " 37: 0,    2,       5,        " ( 3   4   8   4   3  10   2  10   3   4  10   5   9   1   0 )
  "133: 0,    2,             7,  " ( 1   6  10   6   1   8   0   8   1   6   8   7  11   3   2 )
  "161: 0,             5,    7,  " (11   3   6   9   6   3   6   9   5   0   9   3   7   4   8 )
  " 26:    1,    3, 4,           " ( 2   7  11   7   2   9   1   9   2   7   9   4   8   0   3 )
  " 74:    1,    3,       6,     " ( 0   5   9   5   0  11   3  11   0   5  11   6  10   2   1 )
  " 82:    1,       4,    6,     " ( 8   0   7  10   7   0   7  10   6   1  10   0   4   5   9 )
  "164:       2,       5,    7,  " ( 9   1   4  11   4   1   4  11   7   2  11   1   5   6  10 )
  " 88:          3, 4,    6,     " (10   2   5   8   5   2   5   8   4   3   8   2   6   7  11 )
  "167: 0, 1, 2,       5,    7,  " ( 5   2  10   2   5   8   4   8   5   2   8   3  11   7   6 )
  " 91: 0, 1,    3, 4,    6,     " ( 4   1   9   1   4  11   7  11   4   1  11   2  10   6   5 )
  "173: 0,    2, 3,    5,    7,  " ( 7   0   8   0   7  10   6  10   7   0  10   1   9   5   4 )
  "181: 0,    2,    4, 5,    7,  " ( 9   5   0  11   0   5   0  11   3   6  11   5   1   2  10 )
  "229: 0,    2,       5, 6, 7,  " (11   7   2   9   2   7   2   9   1   4   9   7   3   0   8 )
  " 94:    1, 2, 3, 4,    6,     " ( 6   3  11   3   6   9   5   9   6   3   9   0   8   4   7 )
  "122:    1,    3, 4, 5, 6,     " (10   6   1   8   1   6   1   8   0   7   8   6   2   3  11 )
  "218:    1,    3, 4,    6, 7,  " ( 8   4   3  10   3   4   3  10   2   5  10   4   0   1   9 ))

(define-mc-table +mc-tiling-7.4.2+ (16 27)
  "tiling table for case 7.4.2

For each of the case above, the specific triangulation of the edge
intersection points is given.
When a case is ambiguous, there is an auxiliary table that contains
the face number to test and the tiling table contains the specific
triangulations depending on the results
A minus sign means to invert the result of the test."
  " 37: 0,    2,       5,        " (  9   4   8   4   9   5  10   5   9   1  10   9  10   1   2   0   2   1   2   0   3   8   3   0   9   8   0 )
  "133: 0,    2,             7,  " ( 11   6  10   6  11   7   8   7  11   3   8  11   8   3   0   2   0   3   0   2   1  10   1   2  11  10   2 )
  "161: 0,             5,    7,  " ( 11   3   8   0   8   3   8   0   9   8   9   4   5   4   9   4   5   7   6   7   5   7   6  11   7  11   8 )
  " 26:    1,    3, 4,           " (  8   7  11   7   8   4   9   4   8   0   9   8   9   0   1   3   1   0   1   3   2  11   2   3   8  11   3 )
  " 74:    1,    3,       6,     " ( 10   5   9   5  10   6  11   6  10   2  11  10  11   2   3   1   3   2   3   1   0   9   0   1  10   9   1 )
  " 82:    1,       4,    6,     " (  8   0   9   1   9   0   9   1  10   9  10   5   6   5  10   5   6   4   7   4   6   4   7   8   4   8   9 )
  "164:       2,       5,    7,  " (  9   1  10   2  10   1  10   2  11  10  11   6   7   6  11   6   7   5   4   5   7   5   4   9   5   9  10 )
  " 88:          3, 4,    6,     " ( 10   2  11   3  11   2  11   3   8  11   8   7   4   7   8   7   4   6   5   6   4   6   5  10   6  10  11 )
  "167: 0, 1, 2,       5,    7,  " ( 11   2  10   2  11   3   8   3  11   7   8  11   8   7   4   6   4   7   4   6   5  10   5   6  11  10   6 )
  " 91: 0, 1,    3, 4,    6,     " ( 10   1   9   1  10   2  11   2  10   6  11  10  11   6   7   5   7   6   7   5   4   9   4   5  10   9   5 )
  "173: 0,    2, 3,    5,    7,  " (  9   0   8   0   9   1  10   1   9   5  10   9  10   5   6   4   6   5   6   4   7   8   7   4   9   8   4 )
  "181: 0,    2,    4, 5,    7,  " (  9   5  10   6  10   5  10   6  11  10  11   2   3   2  11   2   3   1   0   1   3   1   0   9   1   9  10 )
  "229: 0,    2,       5, 6, 7,  " ( 11   7   8   4   8   7   8   4   9   8   9   0   1   0   9   0   1   3   2   3   1   3   2  11   3  11   8 )
  " 94:    1, 2, 3, 4,    6,     " (  8   3  11   3   8   0   9   0   8   4   9   8   9   4   5   7   5   4   5   7   6  11   6   7   8  11   7 )
  "122:    1,    3, 4, 5, 6,     " ( 10   6  11   7  11   6  11   7   8  11   8   3   0   3   8   3   0   2   1   2   0   2   1  10   2  10  11 )
  "218:    1,    3, 4,    6, 7,  " (  8   4   9   5   9   4   9   5  10   9  10   1   2   1  10   1   2   0   3   0   2   0   3   8   0   8   9 ))

(define-mc-table +mc-tiling-8+ (6 6)
  "tiling table for case 8

For each of the case above, the specific triangulation of the edge
intersection points is given.
When a case is ambiguous, there is an auxiliary table that contains
the face number to test and the tiling table contains the specific
triangulations depending on the results
A minus sign means to invert the result of the test."
  " 15: 0, 1, 2, 3,              " (9   8  10  10   8  11 )
  " 51: 0, 1,       4, 5,        " (1   5   3   3   5   7 )
  "153: 0,       3, 4,       7,  " (0   4   2   4   6   2 )
  "102:    1, 2,       5, 6,     " (0   2   4   4   2   6 )
  "204:       2, 3,       6, 7,  " (1   3   5   3   7   5 )
  "240:             4, 5, 6, 7,  " (9  10   8  10  11   8 ))

(define-mc-table +mc-tiling-9+ (8 12)
  "tiling table for case 9

For each of the case above, the specific triangulation of the edge
intersection points is given.
When a case is ambiguous, there is an auxiliary table that contains
the face number to test and the tiling table contains the specific
triangulations depending on the results
A minus sign means to invert the result of the test."
  " 39: 0, 1, 2,       5,        " ( 2  10   5   3   2   5   3   5   4   3   4   8 )
  " 27: 0, 1,    3, 4,           " ( 4   7  11   9   4  11   9  11   2   9   2   1 )
  "141: 0,    2, 3,          7,  " (10   7   6   1   7  10   1   8   7   1   0   8 )
  "177: 0,          4, 5,    7,  " ( 3   6  11   0   6   3   0   5   6   0   9   5 )
  " 78:    1, 2, 3,       6,     " ( 3  11   6   0   3   6   0   6   5   0   5   9 )
  "114:    1,       4, 5, 6,     " (10   6   7   1  10   7   1   7   8   1   8   0 )
  "228:       2,       5, 6, 7,  " ( 4  11   7   9  11   4   9   2  11   9   1   2 )
  "216:          3, 4,    6, 7,  " ( 2   5  10   3   5   2   3   4   5   3   8   4 ))

(define-mc-table +mc-test-10+ (6 3)
  "test table for case 10

2 faces to test + eventually the interior
When the tests on both specified faces are positive : 4 middle triangles (1)
When the test on the first  specified face is positive : 8 first triangles
When the test on the second specified face is positive : 8 next triangles
When the tests on both specified faces are negative :
- if the test on the interior is negative : 4 middle triangles
- if the test on the interior is positive : 8 last triangles

For each of the case above, the specific triangulation of the edge
intersection points is given.
When a case is ambiguous, there is an auxiliary table that contains
the face number to test and the tiling table contains the specific
triangulations depending on the results
A minus sign means to invert the result of the test."
  "195: 0, 1,             6, 7,  " ( 2   4   7 )
  " 85: 0,    2,    4,    6,     " ( 5   6   7 )
  "105: 0,       3,    5, 6,     " ( 1   3   7 )
  "150:    1, 2,    4,       7,  " ( 1   3   7 )
  "170:    1,    3,    5,    7,  " ( 5   6   7 )
  " 60:       2, 3, 4, 5,        " ( 2   4   7 ))

(define-mc-table +mc-tiling-10.1.1+ (6 12)
  "tiling table for case 10.1.1

For each of the case above, the specific triangulation of the edge
intersection points is given.
When a case is ambiguous, there is an auxiliary table that contains
the face number to test and the tiling table contains the specific
triangulations depending on the results
A minus sign means to invert the result of the test."
  "195: 0, 1,             6, 7,  " ( 5  10   7  11   7  10   8   1   9   1   8   3 )
  " 85: 0,    2,    4,    6,     " ( 1   2   5   6   5   2   4   3   0   3   4   7 )
  "105: 0,       3,    5, 6,     " (11   0   8   0  11   2   4   9   6  10   6   9 )
  "150:    1, 2,    4,       7,  " ( 9   0  10   2  10   0   6   8   4   8   6  11 )
  "170:    1,    3,    5,    7,  " ( 7   2   3   2   7   6   0   1   4   5   4   1 )
  " 60:       2, 3, 4, 5,        " ( 7   9   5   9   7   8  10   1  11   3  11   1 ))

(define-mc-table +mc-tiling-10.1.1-inverted+ (6 12)
  "tiling table for case 10.1.1 inverted

For each of the case above, the specific triangulation of the edge
intersection points is given.
When a case is ambiguous, there is an auxiliary table that contains
the face number to test and the tiling table contains the specific
triangulations depending on the results
A minus sign means to invert the result of the test."
  "195: 0, 1,             6, 7,  " ( 5   9   7   8   7   9  11   1  10   1  11   3 )
  " 85: 0,    2,    4,    6,     " ( 3   2   7   6   7   2   4   1   0   1   4   5 )
  "105: 0,       3,    5, 6,     " (10   0   9   0  10   2   4   8   6  11   6   8 )
  "150:    1, 2,    4,       7,  " ( 8   0  11   2  11   0   6   9   4   9   6  10 )
  "170:    1,    3,    5,    7,  " ( 5   2   1   2   5   6   0   3   4   7   4   3 )
  " 60:       2, 3, 4, 5,        " ( 7  10   5  10   7  11   9   1   8   3   8   1 ))

(define-mc-table +mc-tiling-10.1.2+ (6 24)
  "tiling table for case 10.1.2

For each of the case above, the specific triangulation of the edge
intersection points is given.
When a case is ambiguous, there is an auxiliary table that contains
the face number to test and the tiling table contains the specific
triangulations depending on the results
A minus sign means to invert the result of the test."
  "195: 0, 1,             6, 7,  " ( 3  11   7   3   7   8   9   8   7   5   9   7   9   5  10   9  10   1   3   1  10  11   3  10 )
  " 85: 0,    2,    4,    6,     " ( 7   6   5   7   5   4   0   4   5   1   0   5   0   1   2   0   2   3   7   3   2   6   7   2 )
  "105: 0,       3,    5, 6,     " (11   2  10   6  11  10  11   6   4  11   4   8   0   8   4   9   0   4   0   9  10   0  10   2 )
  "150:    1, 2,    4,       7,  " (11   2  10  11  10   6   4   6  10   9   4  10   4   9   0   4   0   8  11   8   0   2  11   0 )
  "170:    1,    3,    5,    7,  " ( 7   6   5   4   7   5   7   4   0   7   0   3   2   3   0   1   2   0   2   1   5   2   5   6 )
  " 60:       2, 3, 4, 5,        " ( 7   8   3  11   7   3   7  11  10   7  10   5   9   5  10   1   9  10   9   1   3   9   3   8 ))

(define-mc-table +mc-tiling-10.2+ (6 24)
  "tiling table for case 10.2

For each of the case above, the specific triangulation of the edge
intersection points is given.
When a case is ambiguous, there is an auxiliary table that contains
the face number to test and the tiling table contains the specific
triangulations depending on the results
A minus sign means to invert the result of the test."
  "195: 0, 1,             6, 7,  " (12   5   9  12   9   8  12   8   3  12   3   1  12   1  10  12  10  11  12  11   7  12   7   5 )
  " 85: 0,    2,    4,    6,     " (12   1   0  12   0   4  12   4   7  12   7   3  12   3   2  12   2   6  12   6   5  12   5   1 )
  "105: 0,       3,    5, 6,     " ( 4   8  12   6   4  12  10   6  12   9  10  12   0   9  12   2   0  12  11   2  12   8  11  12 )
  "150:    1, 2,    4,       7,  " (12   9   4  12   4   6  12   6  11  12  11   8  12   8   0  12   0   2  12   2  10  12  10   9 )
  "170:    1,    3,    5,    7,  " ( 0   3  12   4   0  12   5   4  12   1   5  12   2   1  12   6   2  12   7   6  12   3   7  12 )
  " 60:       2, 3, 4, 5,        " (10   5  12  11  10  12   3  11  12   1   3  12   9   1  12   8   9  12   7   8  12   5   7  12 ))

(define-mc-table +mc-tiling-10.2-inverted+ (6 24)
  "tiling table for case 10.2 inverted

For each of the case above, the specific triangulation of the edge
intersection points is given.
When a case is ambiguous, there is an auxiliary table that contains
the face number to test and the tiling table contains the specific
triangulations depending on the results
A minus sign means to invert the result of the test."
  "195: 0, 1,             6, 7,  " ( 8   7  12   9   8  12   1   9  12   3   1  12  11   3  12  10  11  12   5  10  12   7   5  12 )
  " 85: 0,    2,    4,    6,     " ( 4   5  12   0   4  12   3   0  12   7   3  12   6   7  12   2   6  12   1   2  12   5   1  12 )
  "105: 0,       3,    5, 6,     " (12  11   6  12   6   4  12   4   9  12   9  10  12  10   2  12   2   0  12   0   8  12   8  11 )
  "150:    1, 2,    4,       7,  " ( 6  10  12   4   6  12   8   4  12  11   8  12   2  11  12   0   2  12   9   0  12  10   9  12 )
  "170:    1,    3,    5,    7,  " (12   7   4  12   4   0  12   0   1  12   1   5  12   5   6  12   6   2  12   2   3  12   3   7 )
  " 60:       2, 3, 4, 5,        " (12   7  11  12  11  10  12  10   1  12   1   3  12   3   8  12   8   9  12   9   5  12   5   7 ))

(define-mc-table +mc-tiling-11+ (12 12)
  "tiling table for case 11

For each of the case above, the specific triangulation of the edge
intersection points is given.
When a case is ambiguous, there is an auxiliary table that contains
the face number to test and the tiling table contains the specific
triangulations depending on the results
A minus sign means to invert the result of the test."
  " 23: 0, 1, 2,    4,           " (2  10   9   2   9   7   2   7   3   7   9   4 )
  "139: 0, 1,    3,          7,  " (1   6   2   1   8   6   1   9   8   8   7   6 )
  " 99: 0, 1,          5, 6,     " (8   3   1   8   1   6   8   6   4   6   1  10 )
  " 77: 0,    2, 3,       6,     " (0   8  11   0  11   5   0   5   1   5  11   6 )
  " 57: 0,       3, 4, 5,        " (9   5   7   9   7   2   9   2   0   2   7  11 )
  "209: 0,          4,    6, 7,  " (5   0   4   5  11   0   5  10  11  11   3   0 )
  " 46:    1, 2, 3,    5,        " (5   4   0   5   0  11   5  11  10  11   0   3 )
  "198:    1, 2,          6, 7,  " (9   7   5   9   2   7   9   0   2   2  11   7 )
  "178:    1,       4, 5,    7,  " (0  11   8   0   5  11   0   1   5   5   6  11 )
  "156:       2, 3, 4,       7,  " (8   1   3   8   6   1   8   4   6   6  10   1 )
  "116:       2,    4, 5, 6,     " (1   2   6   1   6   8   1   8   9   8   6   7 )
  "232:          3,    5, 6, 7,  " (2   9  10   2   7   9   2   3   7   7   4   9 ))

(define-mc-table +mc-test-12+ (24 4)
  "test table for case 12

2 faces to test + eventually the interior
When the tests on both specified faces are positive : 4 middle triangles (1)
When the test on the first  specified face is positive : 8 first triangles
When the test on the second specified face is positive : 8 next triangles
When the tests on both specified faces are negative :
- if the test on the interior is negative : 4 middle triangles
- if the test on the interior is positive : 8 last triangles
The support edge for the interior test is marked as the 4th column.

For each of the case above, the specific triangulation of the edge
intersection points is given.
When a case is ambiguous, there is an auxiliary table that contains
the face number to test and the tiling table contains the specific
triangulations depending on the results
A minus sign means to invert the result of the test."
  "135: 0, 1, 2,             7,  " ( 4   3   7   11 )
  " 75: 0, 1,    3,       6,     " ( 3   2   7   10 )
  " 83: 0, 1,       4,    6,     " ( 2   6   7    5 )
  "163: 0, 1,          5,    7,  " ( 6   4   7    7 )
  " 45: 0,    2, 3,    5,        " ( 2   1   7    9 )
  " 53: 0,    2,    4, 5,        " ( 5   2   7    1 )
  "149: 0,    2,    4,       7,  " ( 5   3   7    2 )
  "101: 0,    2,       5, 6,     " ( 5   1   7    0 )
  "197: 0,    2,          6, 7,  " ( 5   4   7    3 )
  " 89: 0,       3, 4,    6,     " ( 6   3   7    6 )
  "169: 0,       3,    5,    7,  " ( 1   6   7    4 )
  "225: 0,             5, 6, 7,  " ( 1   4   7    8 )
  " 30:    1, 2, 3, 4,           " ( 4   1   7    8 )
  " 86:    1, 2,    4,    6,     " ( 6   1   7    4 )
  "166:    1, 2,       5,    7,  " ( 3   6   7    6 )
  " 58:    1,    3, 4, 5,        " ( 4   5   7    3 )
  "154:    1,    3, 4,       7,  " ( 1   5   7    0 )
  "106:    1,    3,    5, 6,     " ( 3   5   7    2 )
  "202:    1,    3,       6, 7,  " ( 2   5   7    1 )
  "210:    1,       4,    6, 7,  " ( 1   2   7    9 )
  " 92:       2, 3, 4,    6,     " ( 4   6   7    7 )
  "172:       2, 3,    5,    7,  " ( 6   2   7    5 )
  "180:       2,    4, 5,    7,  " ( 2   3   7   10 )
  "120:          3, 4, 5, 6,     " ( 3   4   7   11 ))

(define-mc-table +mc-tiling-12.1.1+ (24 12)
  "tiling table for case 12.1.1

intersection points is given.
When a case is ambiguous, there is an auxiliary table that contains
the face number to test and the tiling table contains the specific
For each of the case above, the specific triangulation of the edge
triangulations depending on the results
A minus sign means to invert the result of the test."
  "135: 0, 1, 2,             7,  " ( 7   6  11  10   3   2   3  10   8   9   8  10 )
  " 75: 0, 1,    3,       6,     " ( 6   5  10   9   2   1   2   9  11   8  11   9 )
  " 83: 0, 1,       4,    6,     " (10   6   5   7   9   4   9   7   1   3   1   7 )
  "163: 0, 1,          5,    7,  " ( 7   6  11   4   8   5   3   5   8   5   3   1 )
  " 45: 0,    2, 3,    5,        " ( 5   4   9   8   1   0   1   8  10  11  10   8 )
  " 53: 0,    2,    4, 5,        " ( 1   2  10   0   9   3   5   3   9   3   5   7 )
  "149: 0,    2,    4,       7,  " (10   1   2   0  11   3  11   0   6   4   6   0 )
  "101: 0,    2,       5, 6,     " ( 8   3   0   2   9   1   9   2   4   6   4   2 )
  "197: 0,    2,          6, 7,  " ( 3   0   8   2  11   1   7   1  11   1   7   5 )
  " 89: 0,       3, 4,    6,     " ( 6   5  10   7  11   4   2   4  11   4   2   0 )
  "169: 0,       3,    5,    7,  " ( 9   5   4   6   8   7   8   6   0   2   0   6 )
  "225: 0,             5, 6, 7,  " ( 8   3   0   7   4  11   9  11   4  11   9  10 )
  " 30:    1, 2, 3, 4,           " ( 4   7   8  11   0   3   0  11   9  10   9  11 )
  " 86:    1, 2,    4,    6,     " ( 4   7   8   5   9   6   0   6   9   6   0   2 )
  "166:    1, 2,       5,    7,  " (11   7   6   4  10   5  10   4   2   0   2   4 )
  " 58:    1,    3, 4, 5,        " (11   2   3   1   8   0   8   1   7   5   7   1 )
  "154:    1,    3, 4,       7,  " ( 0   1   9   3   8   2   4   2   8   2   4   6 )
  "106:    1,    3,    5, 6,     " ( 2   3  11   1  10   0   6   0  10   0   6   4 )
  "202:    1,    3,       6, 7,  " ( 9   0   1   3  10   2  10   3   5   7   5   3 )
  "210:    1,       4,    6, 7,  " ( 9   0   1   4   5   8  10   8   5   8  10  11 )
  " 92:       2, 3, 4,    6,     " ( 8   4   7   5  11   6  11   5   3   1   3   5 )
  "172:       2, 3,    5,    7,  " ( 5   4   9   6  10   7   1   7  10   7   1   3 )
  "180:       2,    4, 5,    7,  " (10   1   2   5   6   9  11   9   6   9  11   8 )
  "120:          3, 4, 5, 6,     " (11   2   3   6   7  10   8  10   7  10   8   9 ))

(define-mc-table +mc-tiling-12.1.1-inverted+ (24 12)
  "tiling table for case 12.1.1 inverted

For each of the case above, the specific triangulation of the edge
intersection points is given.
When a case is ambiguous, there is an auxiliary table that contains
the face number to test and the tiling table contains the specific
triangulations depending on the results
A minus sign means to invert the result of the test."
  "135: 0, 1, 2,             7,  " ( 3   2  11  10   7   6   7  10   8   9   8  10 )
  " 75: 0, 1,    3,       6,     " ( 2   1  10   9   6   5   6   9  11   8  11   9 )
  " 83: 0, 1,       4,    6,     " ( 9   4   5   7  10   6  10   7   1   3   1   7 )
  "163: 0, 1,          5,    7,  " ( 7   4   8   6  11   5   3   5  11   5   3   1 )
  " 45: 0,    2, 3,    5,        " ( 1   0   9   8   5   4   5   8  10  11  10   8 )
  " 53: 0,    2,    4, 5,        " ( 1   0   9   2  10   3   5   3  10   3   5   7 )
  "149: 0,    2,    4,       7,  " (11   3   2   0  10   1  10   0   6   4   6   0 )
  "101: 0,    2,       5, 6,     " ( 9   1   0   2   8   3   8   2   4   6   4   2 )
  "197: 0,    2,          6, 7,  " ( 3   2  11   0   8   1   7   1   8   1   7   5 )
  " 89: 0,       3, 4,    6,     " ( 6   7  11   5  10   4   2   4  10   4   2   0 )
  "169: 0,       3,    5,    7,  " ( 8   7   4   6   9   5   9   6   0   2   0   6 )
  "225: 0,             5, 6, 7,  " ( 8   7   4   3   0  11   9  11   0  11   9  10 )
  " 30:    1, 2, 3, 4,           " ( 0   3   8  11   4   7   4  11   9  10   9  11 )
  " 86:    1, 2,    4,    6,     " ( 4   5   9   7   8   6   0   6   8   6   0   2 )
  "166:    1, 2,       5,    7,  " (10   5   6   4  11   7  11   4   2   0   2   4 )
  " 58:    1,    3, 4, 5,        " ( 8   0   3   1  11   2  11   1   7   5   7   1 )
  "154:    1,    3, 4,       7,  " ( 0   3   8   1   9   2   4   2   9   2   4   6 )
  "106:    1,    3,    5, 6,     " ( 2   1  10   3  11   0   6   0  11   0   6   4 )
  "202:    1,    3,       6, 7,  " (10   2   1   3   9   0   9   3   5   7   5   3 )
  "210:    1,       4,    6, 7,  " ( 9   4   5   0   1   8  10   8   1   8  10  11 )
  " 92:       2, 3, 4,    6,     " (11   6   7   5   8   4   8   5   3   1   3   5 )
  "172:       2, 3,    5,    7,  " ( 5   6  10   4   9   7   1   7   9   7   1   3 )
  "180:       2,    4, 5,    7,  " (10   5   6   1   2   9  11   9   2   9  11   8 )
  "120:          3, 4, 5, 6,     " (11   6   7   2   3  10   8  10   3  10   8   9 ))

(define-mc-table +mc-tiling-12.1.2+ (24 24)
  "tiling table for case 12.1.2

For each of the case above, the specific triangulation of the edge
intersection points is given.
When a case is ambiguous, there is an auxiliary table that contains
the face number to test and the tiling table contains the specific
triangulations depending on the results
A minus sign means to invert the result of the test."
  "135: 0, 1, 2,             7,  " ( 7   3  11   3   7   8   9   8   7   6   9   7   9   6  10   2  10   6  11   2   6   2  11   3 )
  " 75: 0, 1,    3,       6,     " ( 6   2  10   2   6  11   8  11   6   5   8   6   8   5   9   1   9   5  10   1   5   1  10   2 )
  " 83: 0, 1,       4,    6,     " (10   9   5   9  10   1   3   1  10   6   3  10   3   6   7   4   7   6   5   4   6   4   5   9 )
  "163: 0, 1,          5,    7,  " ( 7   8  11   3  11   8  11   3   1  11   1   6   5   6   1   6   5   4   6   4   7   8   7   4 )
  " 45: 0,    2, 3,    5,        " ( 5   1   9   1   5  10  11  10   5   4  11   5  11   4   8   0   8   4   9   0   4   0   9   1 )
  " 53: 0,    2,    4, 5,        " ( 1   9  10   5  10   9  10   5   7  10   7   2   3   2   7   2   3   0   2   0   1   9   1   0 )
  "149: 0,    2,    4,       7,  " (10  11   2  11  10   6   4   6  10   1   4  10   4   1   0   3   0   1   2   3   1   3   2  11 )
  "101: 0,    2,       5, 6,     " ( 8   9   0   9   8   4   6   4   8   3   6   8   6   3   2   1   2   3   0   1   3   1   0   9 )
  "197: 0,    2,          6, 7,  " ( 3  11   8   7   8  11   8   7   5   8   5   0   1   0   5   0   1   2   0   2   3  11   3   2 )
  " 89: 0,       3, 4,    6,     " ( 6  11  10   2  10  11  10   2   0  10   0   5   4   5   0   5   4   7   5   7   6  11   6   7 )
  "169: 0,       3,    5,    7,  " ( 9   8   4   8   9   0   2   0   9   5   2   9   2   5   6   7   6   5   4   7   5   7   4   8 )
  "225: 0,             5, 6, 7,  " ( 8   4   0   9   0   4   0   9  10   0  10   3  11   3  10   3  11   7   3   7   8   4   8   7 )
  " 30:    1, 2, 3, 4,           " ( 4   0   8   0   4   9  10   9   4   7  10   4  10   7  11   3  11   7   8   3   7   3   8   0 )
  " 86:    1, 2,    4,    6,     " ( 4   9   8   0   8   9   8   0   2   8   2   7   6   7   2   7   6   5   7   5   4   9   4   5 )
  "166:    1, 2,       5,    7,  " (11  10   6  10  11   2   0   2  11   7   0  11   0   7   4   5   4   7   6   5   7   5   6  10 )
  " 58:    1,    3, 4, 5,        " (11   8   3   8  11   7   5   7  11   2   5  11   5   2   1   0   1   2   3   0   2   0   3   8 )
  "154:    1,    3, 4,       7,  " ( 0   8   9   4   9   8   9   4   6   9   6   1   2   1   6   1   2   3   1   3   0   8   0   3 )
  "106:    1,    3,    5, 6,     " ( 2  10  11   6  11  10  11   6   4  11   4   3   0   3   4   3   0   1   3   1   2  10   2   1 )
  "202:    1,    3,       6, 7,  " ( 9  10   1  10   9   5   7   5   9   0   7   9   7   0   3   2   3   0   1   2   0   2   1  10 )
  "210:    1,       4,    6, 7,  " ( 9   5   1  10   1   5   1  10  11   1  11   0   8   0  11   0   8   4   0   4   9   5   9   4 )
  " 92:       2, 3, 4,    6,     " ( 8  11   7  11   8   3   1   3   8   4   1   8   1   4   5   6   5   4   7   6   4   6   7  11 )
  "172:       2, 3,    5,    7,  " ( 5  10   9   1   9  10   9   1   3   9   3   4   7   4   3   4   7   6   4   6   5  10   5   6 )
  "180:       2,    4, 5,    7,  " (10   6   2  11   2   6   2  11   8   2   8   1   9   1   8   1   9   5   1   5  10   6  10   5 )
  "120:          3, 4, 5, 6,     " (11   7   3   8   3   7   3   8   9   3   9   2  10   2   9   2  10   6   2   6  11   7  11   6 ))

(define-mc-table +mc-tiling-12.2+ (24 24)
  "tiling table for case 12.2

For each of the case above, the specific triangulation of the edge
intersection points is given.
When a case is ambiguous, there is an auxiliary table that contains
the face number to test and the tiling table contains the specific
triangulations depending on the results
A minus sign means to invert the result of the test."
  "135: 0, 1, 2,             7,  " (  9   8  12  10   9  12   2  10  12   3   2  12  11   3  12   6  11  12   7   6  12   8   7  12 )
  " 75: 0, 1,    3,       6,     " (  8  11  12   9   8  12   1   9  12   2   1  12  10   2  12   5  10  12   6   5  12  11   6  12 )
  " 83: 0, 1,       4,    6,     " (  3   1  12   7   3  12   4   7  12   9   4  12   5   9  12   6   5  12  10   6  12   1  10  12 )
  "163: 0, 1,          5,    7,  " ( 12   3   1  12   1   5  12   5   6  12   6  11  12  11   7  12   7   4  12   4   8  12   8   3 )
  " 45: 0,    2, 3,    5,        " ( 11  10  12   8  11  12   0   8  12   1   0  12   9   1  12   4   9  12   5   4  12  10   5  12 )
  " 53: 0,    2,    4, 5,        " ( 12   5   7  12   7   3  12   3   2  12   2  10  12  10   1  12   1   0  12   0   9  12   9   5 )
  "149: 0,    2,    4,       7,  " (  4   6  12   0   4  12   1   0  12  10   1  12   2  10  12   3   2  12  11   3  12   6  11  12 )
  "101: 0,    2,       5, 6,     " (  6   4  12   2   6  12   3   2  12   8   3  12   0   8  12   1   0  12   9   1  12   4   9  12 )
  "197: 0,    2,          6, 7,  " ( 12   7   5  12   5   1  12   1   0  12   0   8  12   8   3  12   3   2  12   2  11  12  11   7 )
  " 89: 0,       3, 4,    6,     " ( 12   2   0  12   0   4  12   4   5  12   5  10  12  10   6  12   6   7  12   7  11  12  11   2 )
  "169: 0,       3,    5,    7,  " (  2   0  12   6   2  12   7   6  12   8   7  12   4   8  12   5   4  12   9   5  12   0   9  12 )
  "225: 0,             5, 6, 7,  " ( 12   9  10  12  10  11  12  11   7  12   7   4  12   4   8  12   8   3  12   3   0  12   0   9 )
  " 30:    1, 2, 3, 4,           " ( 10   9  12  11  10  12   7  11  12   4   7  12   8   4  12   3   8  12   0   3  12   9   0  12 )
  " 86:    1, 2,    4,    6,     " ( 12   0   2  12   2   6  12   6   7  12   7   8  12   8   4  12   4   5  12   5   9  12   9   0 )
  "166:    1, 2,       5,    7,  " (  0   2  12   4   0  12   5   4  12  10   5  12   6  10  12   7   6  12  11   7  12   2  11  12 )
  " 58:    1,    3, 4, 5,        " (  5   7  12   1   5  12   0   1  12   8   0  12   3   8  12   2   3  12  11   2  12   7  11  12 )
  "154:    1,    3, 4,       7,  " ( 12   4   6  12   6   2  12   2   3  12   3   8  12   8   0  12   0   1  12   1   9  12   9   4 )
  "106:    1,    3,    5, 6,     " ( 12   6   4  12   4   0  12   0   1  12   1  10  12  10   2  12   2   3  12   3  11  12  11   6 )
  "202:    1,    3,       6, 7,  " (  7   5  12   3   7  12   2   3  12  10   2  12   1  10  12   0   1  12   9   0  12   5   9  12 )
  "210:    1,       4,    6, 7,  " ( 12  10  11  12  11   8  12   8   0  12   0   1  12   1   9  12   9   4  12   4   5  12   5  10 )
  " 92:       2, 3, 4,    6,     " (  1   3  12   5   1  12   6   5  12  11   6  12   7  11  12   4   7  12   8   4  12   3   8  12 )
  "172:       2, 3,    5,    7,  " ( 12   1   3  12   3   7  12   7   4  12   4   9  12   9   5  12   5   6  12   6  10  12  10   1 )
  "180:       2,    4, 5,    7,  " ( 12  11   8  12   8   9  12   9   1  12   1   2  12   2  10  12  10   5  12   5   6  12   6  11 )
  "120:          3, 4, 5, 6,     " ( 12   8   9  12   9  10  12  10   2  12   2   3  12   3  11  12  11   6  12   6   7  12   7   8 ))

(define-mc-table +mc-tiling-12.2-inverted+ (24 24)
  "tiling table for case 12.2 inverted

For each of the case above, the specific triangulation of the edge
intersection points is given.
When a case is ambiguous, there is an auxiliary table that contains
the face number to test and the tiling table contains the specific
triangulations depending on the results
A minus sign means to invert the result of the test."
  "135: 0, 1, 2,             7,  " (12   2  11  12  11   7  12   7   6  12   6  10  12  10   9  12   9   8  12   8   3  12   3   2 )
  " 75: 0, 1,    3,       6,     " (12   1  10  12  10   6  12   6   5  12   5   9  12   9   8  12   8  11  12  11   2  12   2   1 )
  " 83: 0, 1,       4,    6,     " (12   4   5  12   5  10  12  10   6  12   6   7  12   7   3  12   3   1  12   1   9  12   9   4 )
  "163: 0, 1,          5,    7,  " ( 7   6  12   8   7  12   4   8  12   5   4  12   1   5  12   3   1  12  11   3  12   6  11  12 )
  " 45: 0,    2, 3,    5,        " (12   0   9  12   9   5  12   5   4  12   4   8  12   8  11  12  11  10  12  10   1  12   1   0 )
  " 53: 0,    2,    4, 5,        " ( 1   2  12   9   1  12   0   9  12   3   0  12   7   3  12   5   7  12  10   5  12   2  10  12 )
  "149: 0,    2,    4,       7,  " (12   1   2  12   2  11  12  11   3  12   3   0  12   0   4  12   4   6  12   6  10  12  10   1 )
  "101: 0,    2,       5, 6,     " (12   3   0  12   0   9  12   9   1  12   1   2  12   2   6  12   6   4  12   4   8  12   8   3 )
  "197: 0,    2,          6, 7,  " ( 3   0  12  11   3  12   2  11  12   1   2  12   5   1  12   7   5  12   8   7  12   0   8  12 )
  " 89: 0,       3, 4,    6,     " ( 6   5  12  11   6  12   7  11  12   4   7  12   0   4  12   2   0  12  10   2  12   5  10  12 )
  "169: 0,       3,    5,    7,  " (12   7   4  12   4   9  12   9   5  12   5   6  12   6   2  12   2   0  12   0   8  12   8   7 )
  "225: 0,             5, 6, 7,  " ( 8   7  12   0   8  12   3   0  12  11   3  12  10  11  12   9  10  12   4   9  12   7   4  12 )
  " 30:    1, 2, 3, 4,           " (12   7   8  12   8   0  12   0   3  12   3  11  12  11  10  12  10   9  12   9   4  12   4   7 )
  " 86:    1, 2,    4,    6,     " ( 4   7  12   9   4  12   5   9  12   6   5  12   2   6  12   0   2  12   8   0  12   7   8  12 )
  "166:    1, 2,       5,    7,  " (12   5   6  12   6  11  12  11   7  12   7   4  12   4   0  12   0   2  12   2  10  12  10   5 )
  " 58:    1,    3, 4, 5,        " (12   0   3  12   3  11  12  11   2  12   2   1  12   1   5  12   5   7  12   7   8  12   8   0 )
  "154:    1,    3, 4,       7,  " ( 0   3  12   9   0  12   1   9  12   2   1  12   6   2  12   4   6  12   8   4  12   3   8  12 )
  "106:    1,    3,    5, 6,     " ( 2   1  12  11   2  12   3  11  12   0   3  12   4   0  12   6   4  12  10   6  12   1  10  12 )
  "202:    1,    3,       6, 7,  " (12   2   1  12   1   9  12   9   0  12   0   3  12   3   7  12   7   5  12   5  10  12  10   2 )
  "210:    1,       4,    6, 7,  " ( 9   0  12   5   9  12   4   5  12   8   4  12  11   8  12  10  11  12   1  10  12   0   1  12 )
  " 92:       2, 3, 4,    6,     " (12   6   7  12   7   8  12   8   4  12   4   5  12   5   1  12   1   3  12   3  11  12  11   6 )
  "172:       2, 3,    5,    7,  " ( 5   4  12  10   5  12   6  10  12   7   6  12   3   7  12   1   3  12   9   1  12   4   9  12 )
  "180:       2,    4, 5,    7,  " (10   1  12   6  10  12   5   6  12   9   5  12   8   9  12  11   8  12   2  11  12   1   2  12 )
  "120:          3, 4, 5, 6,     " (11   2  12   7  11  12   6   7  12  10   6  12   9  10  12   8   9  12   3   8  12   2   3  12 ))

(define-mc-table +mc-test-13+ (2 7)
  "test table for case 13

All faces are to be tested

For each of the case above, the specific triangulation of the edge
intersection points is given.
When a case is ambiguous, there is an auxiliary table that contains
the face number to test and the tiling table contains the specific
triangulations depending on the results
A minus sign means to invert the result of the test."
  "165: 0,    2,       5,    7,  " (1 2 3 4 5 6 7 )
  " 90:    1,    3, 4,    6,     " (2 3 4 1 5 6 7 ))

(define-mc-table +mc-subconfig-13+ (64)
  "subconfiguration table for case 13

Hard-coded tests for the subconfiguration determination

For each of the case above, the specific triangulation of the edge
intersection points is given.
When a case is ambiguous, there is an auxiliary table that contains
the face number to test and the tiling table contains the specific
triangulations depending on the results
A minus sign means to invert the result of the test."
  " 0: 0,0,0,0,0,0 " (0)
  " 1: 1,0,0,0,0,0 " (1)
  " 2: 0,1,0,0,0,0 " (2)
  " 3: 1,1,0,0,0,0 " (7)
  " 4: 0,0,1,0,0,0 " (3)
  " 5: 1,0,1,0,0,0 " (-1)
  " 6: 0,1,1,0,0,0 " (11)
  " 7: 1,1,1,0,0,0 " (-1)
  " 8: 0,0,0,1,0,0 " (4)
  " 9: 1,0,0,1,0,0 " (8)
  "10: 0,1,0,1,0,0 " (-1)
  "11: 1,1,0,1,0,0 " (-1)
  "12: 0,0,1,1,0,0 " (14)
  "13: 1,0,1,1,0,0 " (-1)
  "14: 0,1,1,1,0,0 " (-1)
  "15: 1,1,1,1,0,0 " (-1)
  "16: 0,0,0,0,1,0 " (5)
  "17: 1,0,0,0,1,0 " (9)
  "18: 0,1,0,0,1,0 " (12)
  "19: 1,1,0,0,1,0 " (23)
  "20: 0,0,1,0,1,0 " (15)
  "21: 1,0,1,0,1,0 " (-1)
  "22: 0,1,1,0,1,0 " (21)
  "23: 1,1,1,0,1,0 " (38)
  "24: 0,0,0,1,1,0 " (17)
  "25: 1,0,0,1,1,0 " (20)
  "26: 0,1,0,1,1,0 " (-1)
  "27: 1,1,0,1,1,0 " (36)
  "28: 0,0,1,1,1,0 " (26)
  "29: 1,0,1,1,1,0 " (33)
  "30: 0,1,1,1,1,0 " (30)
  "31: 1,1,1,1,1,0 " (44)
  "32: 0,0,0,0,0,1 " (6)
  "33: 1,0,0,0,0,1 " (10)
  "34: 0,1,0,0,0,1 " (13)
  "35: 1,1,0,0,0,1 " (19)
  "36: 0,0,1,0,0,1 " (16)
  "37: 1,0,1,0,0,1 " (-1)
  "38: 0,1,1,0,0,1 " (25)
  "39: 1,1,1,0,0,1 " (37)
  "40: 0,0,0,1,0,1 " (18)
  "41: 1,0,0,1,0,1 " (24)
  "42: 0,1,0,1,0,1 " (-1)
  "43: 1,1,0,1,0,1 " (35)
  "44: 0,0,1,1,0,1 " (22)
  "45: 1,0,1,1,0,1 " (32)
  "46: 0,1,1,1,0,1 " (29)
  "47: 1,1,1,1,0,1 " (43)
  "48: 0,0,0,0,1,1 " (-1)
  "49: 1,0,0,0,1,1 " (-1)
  "50: 0,1,0,0,1,1 " (-1)
  "51: 1,1,0,0,1,1 " (34)
  "52: 0,0,1,0,1,1 " (-1)
  "53: 1,0,1,0,1,1 " (-1)
  "54: 0,1,1,0,1,1 " (28)
  "55: 1,1,1,0,1,1 " (42)
  "56: 0,0,0,1,1,1 " (-1)
  "57: 1,0,0,1,1,1 " (31)
  "58: 0,1,0,1,1,1 " (-1)
  "59: 1,1,0,1,1,1 " (41)
  "60: 0,0,1,1,1,1 " (27)
  "61: 1,0,1,1,1,1 " (40)
  "62: 0,1,1,1,1,1 " (39)
  "63: 1,1,1,1,1,1 " (45))

(define-mc-table +mc-tiling-13.1+ (2 12)
  "tiling table for case 13.1

For each of the case above, the specific triangulation of the edge
intersection points is given.
When a case is ambiguous, there is an auxiliary table that contains
the face number to test and the tiling table contains the specific
triangulations depending on the results
A minus sign means to invert the result of the test."
  "165: 0,    2,       5,    7,  " (11   7   6   1   2  10   8   3   0   9   5  4 )
  " 90:    1,    3, 4,    6,     " ( 8   4   7   2   3  11   9   0   1  10   6  5 ))

(define-mc-table +mc-tiling-13.1-inverted+ (2 12)
  "tiling table for case 13.1 inverted

For each of the case above, the specific triangulation of the edge
intersection points is given.
When a case is ambiguous, there is an auxiliary table that contains
the face number to test and the tiling table contains the specific
triangulations depending on the results
A minus sign means to invert the result of the test."
  "165: 0,    2,       5,    7,  " (7   4   8  11   3   2   1   0   9   5   6  10 )
  " 90:    1,    3, 4,    6,     " (6   7  11  10   2   1   0   3   8   4   5   9 ))

(define-mc-table +mc-tiling-13.2+ (2 6 18)
  "tiling table for case 13.2

For each of the case above, the specific triangulation of the edge
intersection points is given.
When a case is ambiguous, there is an auxiliary table that contains
the face number to test and the tiling table contains the specific
triangulations depending on the results
A minus sign means to invert the result of the test."
  "165: 0,    2,       5,    7,  " ()
  "1 " (1   2  10  11   7   6   3   4   8   4   3   5   0   5   3   5   0   9 )
  "2 " (8   3   0  11   7   6   9   1   4   2   4   1   4   2   5  10   5   2 )
  "3 " (9   5   4   8   3   0   1   6  10   6   1   7   2   7   1   7   2  11 )
  "4 " (9   5   4   1   2  10  11   3   6   0   6   3   6   0   7   8   7   0 )
  "5 " (9   5   4  11   7   6   0  10   1  10   0   8  10   8   2   3   2   8 )
  "6 " (1   2  10   3   0   8   4   9   7  11   7   9   5  11   9  11   5   6 )
  " 90:    1,    3, 4,    6,     " ()
  "1 " (2   3  11   8   4   7   0   5   9   5   0   6   1   6   0   6   1  10 )
  "2 " (9   0   1   8   4   7  10   2   5   3   5   2   5   3   6  11   6   3 )
  "3 " (6   5  10   9   0   1   2   7  11   7   2   4   3   4   2   4   3   8 )
  "4 " (6   5  10   2   3  11   8   0   7   1   7   0   7   1   4   9   4   1 )
  "5 " (6   5  10   8   4   7   1  11   2  11   1   9  11   9   3   0   3   9 )
  "6 " (2   3  11   0   1   9   5  10   4   8   4  10   6   8  10   8   6   7 ))

(define-mc-table +mc-tiling-13.2-inverted+ (2 6 18)
  "tiling table for case 13.2 inverted

For each of the case above, the specific triangulation of the edge
intersection points is given.
When a case is ambiguous, there is an auxiliary table that contains
the face number to test and the tiling table contains the specific
triangulations depending on the results
A minus sign means to invert the result of the test."
  "165: 0,    2,       5,    7,  " ()
  "1 " (10   5   6  11   3   2   7   0   8   0   7   1   4   1   7   1   4   9 )
  "2 " (11   3   2   7   4   8   9   5   0   6   0   5   0   6   1  10   1   6 )
  "3 " ( 1   0   9   7   4   8   5   2  10   2   5   3   6   3   5   3   6  11 )
  "4 " (10   5   6   1   0   9  11   7   2   4   2   7   2   4   3   8   3   4 )
  "5 " (10   5   6   7   4   8   2  11   1   9   1  11   3   9  11   9   3   0 )
  "6 " (11   3   2   9   1   0   4  10   5  10   4   8  10   8   6   7   6   8 )
  " 90:    1,    3, 4,    6,     " ()
  "1 " ( 6   7  11   8   0   3   4   1   9   1   4   2   5   2   4   2   5  10 )
  "2 " ( 8   0   3   4   5   9  10   6   1   7   1   6   1   7   2  11   2   7 )
  "3 " ( 2   1  10   4   5   9   6   3  11   3   6   0   7   0   6   0   7   8 )
  "4 " ( 6   7  11   2   1  10   8   4   3   5   3   4   3   5   0   9   0   5 )
  "5 " ( 6   7  11   4   5   9   3   8   2  10   2   8   0  10   8  10   0   1 )
  "6 " ( 8   0   3  10   2   1   5  11   6  11   5   9  11   9   7   4   7   9 ))

(define-mc-table +mc-tiling-13.3+ (2 12 30)
  "tiling table for case 13.3

For each of the case above, the specific triangulation of the edge
intersection points is given.
When a case is ambiguous, there is an auxiliary table that contains
the face number to test and the tiling table contains the specific
triangulations depending on the results
A minus sign means to invert the result of the test."
  "165: 0,    2,       5,    7,  " ()
  "1,2 " (11   7   6  12   2  10  12  10   5  12   5   4  12   4   8  12   8   3  12   3   0  12   0   9  12   9   1  12   1   2 )
  "1,4 " ( 1   2  10   9   5  12   0   9  12   3   0  12  11   3  12   6  11  12   7   6  12   8   7  12   4   8  12   5   4  12 )
  "1,5 " (11   7   6  12   5   4  12   4   8  12   8   3  12   3   2  12   2  10  12  10   1  12   1   0  12   0   9  12   9   5 )
  "1,6 " ( 1   2  10  12   3   0  12   0   9  12   9   5  12   5   6  12   6  11  12  11   7  12   7   4  12   4   8  12   8   3 )
  "2,3 " ( 8   3   0  11   7  12   2  11  12   1   2  12   9   1  12   4   9  12   5   4  12  10   5  12   6  10  12   7   6  12 )
  "2,5 " (11   7   6   5   4  12  10   5  12   2  10  12   3   2  12   8   3  12   0   8  12   1   0  12   9   1  12   4   9  12 )
  "2,6 " ( 8   3   0   1   2  12   9   1  12   4   9  12   7   4  12  11   7  12   6  11  12   5   6  12  10   5  12   2  10  12 )
  "3,4 " ( 9   5   4  12   0   8  12   8   7  12   7   6  12   6  10  12  10   1  12   1   2  12   2  11  12  11   3  12   3   0 )
  "3,5 " ( 9   5   4  12   7   6  12   6  10  12  10   1  12   1   0  12   0   8  12   8   3  12   3   2  12   2  11  12  11   7 )
  "3,6 " ( 8   3   0  12   1   2  12   2  11  12  11   7  12   7   4  12   4   9  12   9   5  12   5   6  12   6  10  12  10   1 )
  "4,5 " ( 9   5   4   7   6  12   8   7  12   0   8  12   1   0  12  10   1  12   2  10  12   3   2  12  11   3  12   6  11  12 )
  "4,6 " ( 1   2  10   3   0  12  11   3  12   6  11  12   5   6  12   9   5  12   4   9  12   7   4  12   8   7  12   0   8  12 )
  " 90:    1,    3, 4,    6,     " ()
  "1,2 " ( 8   4   7  12   3  11  12  11   6  12   6   5  12   5   9  12   9   0  12   0   1  12   1  10  12  10   2  12   2   3 )
  "1,4 " ( 2   3  11  10   6  12   1  10  12   0   1  12   8   0  12   7   8  12   4   7  12   9   4  12   5   9  12   6   5  12 )
  "1,5 " ( 8   4   7  12   6   5  12   5   9  12   9   0  12   0   3  12   3  11  12  11   2  12   2   1  12   1  10  12  10   6 )
  "1,6 " ( 2   3  11  12   0   1  12   1  10  12  10   6  12   6   7  12   7   8  12   8   4  12   4   5  12   5   9  12   9   0 )
  "2,3 " ( 0   1   9   8   4  12   3   8  12   2   3  12  10   2  12   5  10  12   6   5  12  11   6  12   7  11  12   4   7  12 )
  "2,5 " ( 8   4   7   6   5  12  11   6  12   3  11  12   0   3  12   9   0  12   1   9  12   2   1  12  10   2  12   5  10  12 )
  "2,6 " ( 9   0   1   2   3  12  10   2  12   5  10  12   4   5  12   8   4  12   7   8  12   6   7  12  11   6  12   3  11  12 )
  "3,4 " ( 6   5  10  12   1   9  12   9   4  12   4   7  12   7  11  12  11   2  12   2   3  12   3   8  12   8   0  12   0   1 )
  "3,5 " ( 6   5  10  12   4   7  12   7  11  12  11   2  12   2   1  12   1   9  12   9   0  12   0   3  12   3   8  12   8   4 )
  "3,6 " ( 9   0   1  12   2   3  12   3   8  12   8   4  12   4   5  12   5  10  12  10   6  12   6   7  12   7  11  12  11   2 )
  "4,5 " ( 6   5  10   4   7  12   9   4  12   1   9  12   2   1  12  11   2  12   3  11  12   0   3  12   8   0  12   7   8  12 )
  "4,6 " ( 2   3  11   0   1  12   8   0  12   7   8  12   6   7  12  10   6  12   5  10  12   4   5  12   9   4  12   1   9  12 ))

(define-mc-table +mc-tiling-13.3-inverted+ (2 12 30)
  "tiling table for case 13.3, inverted

For each of the case above, the specific triangulation of the edge
intersection points is given.
When a case is ambiguous, there is an auxiliary table that contains
the face number to test and the tiling table contains the specific
triangulations depending on the results
A minus sign means to invert the result of the test."
  "165: 0,    2,       5,    7,  " ()
  "1,2 " ( 3   2  11   8   7  12   0   8  12   1   0  12  10   1  12   6  10  12   5   6  12   9   5  12   4   9  12   7   4  12 )
  "1,4 " ( 5   6  10  12   2  11  12  11   7  12   7   4  12   4   9  12   9   1  12   1   0  12   0   8  12   8   3  12   3   2 )
  "1,5 " (10   5   6  12   7   4  12   4   9  12   9   1  12   1   2  12   2  11  12  11   3  12   3   0  12   0   8  12   8   7 )
  "1,6 " (11   3   2  12   1   0  12   0   8  12   8   7  12   7   6  12   6  10  12  10   5  12   5   4  12   4   9  12   9   1 )
  "2,3 " ( 7   4   8  11   3  12   6  11  12   5   6  12   9   5  12   0   9  12   1   0  12  10   1  12   2  10  12   3   2  12 )
  "2,5 " ( 7   4   8   5   6  12   9   5  12   0   9  12   3   0  12  11   3  12   2  11  12   1   2  12  10   1  12   6  10  12 )
  "2,6 " (11   3   2   1   0  12  10   1  12   6  10  12   7   6  12   8   7  12   4   8  12   5   4  12   9   5  12   0   9  12 )
  "3,4 " ( 1   0   9  12   4   8  12   8   3  12   3   2  12   2  10  12  10   5  12   5   6  12   6  11  12  11   7  12   7   4 )
  "3,5 " ( 7   4   8  12   5   6  12   6  11  12  11   3  12   3   0  12   0   9  12   9   1  12   1   2  12   2  10  12  10   5 )
  "3,6 " ( 1   0   9  12   3   2  12   2  10  12  10   5  12   5   4  12   4   8  12   8   7  12   7   6  12   6  11  12  11   3 )
  "4,5 " (10   5   6   7   4  12  11   7  12   2  11  12   1   2  12   9   1  12   0   9  12   3   0  12   8   3  12   4   8  12 )
  "4,6 " ( 9   1   0   3   2  12   8   3  12   4   8  12   5   4  12  10   5  12   6  10  12   7   6  12  11   7  12   2  11  12 )
  " 90:    1,    3, 4,    6,     " ()
  "1,2 " ( 0   3   8   9   4  12   1   9  12   2   1  12  11   2  12   7  11  12   6   7  12  10   6  12   5  10  12   4   5  12 )
  "1,4 " (11   6   7  12   3   8  12   8   4  12   4   5  12   5  10  12  10   2  12   2   1  12   1   9  12   9   0  12   0   3 )
  "1,5 " ( 6   7  11  12   4   5  12   5  10  12  10   2  12   2   3  12   3   8  12   8   0  12   0   1  12   1   9  12   9   4 )
  "1,6 " ( 8   0   3  12   2   1  12   1   9  12   9   4  12   4   7  12   7  11  12  11   6  12   6   5  12   5  10  12  10   2 )
  "2,3 " ( 4   5   9   8   0  12   7   8  12   6   7  12  10   6  12   1  10  12   2   1  12  11   2  12   3  11  12   0   3  12 )
  "2,5 " ( 4   5   9   6   7  12  10   6  12   1  10  12   0   1  12   8   0  12   3   8  12   2   3  12  11   2  12   7  11  12 )
  "2,6 " ( 8   0   3   2   1  12  11   2  12   7  11  12   4   7  12   9   4  12   5   9  12   6   5  12  10   6  12   1  10  12 )
  "3,4 " ( 2   1  10  12   5   9  12   9   0  12   0   3  12   3  11  12  11   6  12   6   7  12   7   8  12   8   4  12   4   5 )
  "3,5 " ( 4   5   9  12   6   7  12   7   8  12   8   0  12   0   1  12   1  10  12  10   2  12   2   3  12   3  11  12  11   6 )
  "3,6 " ( 2   1  10  12   0   3  12   3  11  12  11   6  12   6   5  12   5   9  12   9   4  12   4   7  12   7   8  12   8   0 )
  "4,5 " ( 6   7  11   4   5  12   8   4  12   3   8  12   2   3  12  10   2  12   1  10  12   0   1  12   9   0  12   5   9  12 )
  "4,6 " (10   2   1   0   3  12   9   0  12   5   9  12   6   5  12  11   6  12   7  11  12   4   7  12   8   4  12   3   8  12 ))

(define-mc-table +mc-tiling-13.4+ (2 4 36)
  "tiling table for case 13.4

For each of the case above, the specific triangulation of the edge
intersection points is given.
When a case is ambiguous, there is an auxiliary table that contains
the face number to test and the tiling table contains the specific
triangulations depending on the results
A minus sign means to invert the result of the test."
  "165: 0,    2,       5,    7,  " ()
  "1,2,6 " (12   2  10  12  10   5  12   5   6  12   6  11  12  11   7  12   7   4  12   4   8  12   8   3  12   3   0  12   0   9  12   9   1  12   1   2 )
  "1,4,5 " (11   3  12   6  11  12   7   6  12   8   7  12   4   8  12   5   4  12   9   5  12   0   9  12   1   0  12  10   1  12   2  10  12   3   2  12 )
  "2,3,5 " ( 9   1  12   4   9  12   5   4  12  10   5  12   6  10  12   7   6  12  11   7  12   2  11  12   3   2  12   8   3  12   0   8  12   1   0  12 )
  "3,4,6 " (12   0   8  12   8   7  12   7   4  12   4   9  12   9   5  12   5   6  12   6  10  12  10   1  12   1   2  12   2  11  12  11   3  12   3   0 )
  " 90:    1,    3, 4,    6,     " ()
  "1,2,6 " (12   3  11  12  11   6  12   6   7  12   7   8  12   8   4  12   4   5  12   5   9  12   9   0  12   0   1  12   1  10  12  10   2  12   2   3 )
  "1,4,5 " ( 8   0  12   7   8  12   4   7  12   9   4  12   5   9  12   6   5  12  10   6  12   1  10  12   2   1  12  11   2  12   3  11  12   0   3  12 )
  "2,3,5 " (10   2  12   5  10  12   6   5  12  11   6  12   7  11  12   4   7  12   8   4  12   3   8  12   0   3  12   9   0  12   1   9  12   2   1  12 )
  "3,4,6 " (12   1   9  12   9   4  12   4   5  12   5  10  12  10   6  12   6   7  12   7  11  12  11   2  12   2   3  12   3   8  12   8   0  12   0   1 ))

(define-mc-table +mc-tiling-13.5.1+ (2 4 18)
  "tiling table for case 13.5.1

The support edge for the interior test is marked as the 1st column.
For each of the case above, the specific triangulation of the edge
intersection points is given.
When a case is ambiguous, there is an auxiliary table that contains
the face number to test and the tiling table contains the specific
triangulations depending on the results
A minus sign means to invert the result of the test."
  "165: 0,    2,       5,    7,  " ()
  "1,2,5 " ( 7   6  11   1   0   9  10   3   2   3  10   5   3   5   8   4   8  5 )
  "1,4,6 " ( 1   2  10   7   4   8   3   0  11   6  11   0   9   6   0   6   9  5 )
  "2,3,6 " ( 3   0   8   5   6  10   1   2   9   4   9   2  11   4   2   4  11  7 )
  "3,4,5 " ( 5   4   9   3   2  11   8   1   0   1   8   7   1   7  10   6  10  7 )
  " 90:    1,    3, 4,    6,     " ()
  "1,2,5 " ( 4   7   8   2   1  10  11   0   3   0  11   6   0   6   9   5   9  6 )
  "1,4,6 " ( 2   3  11   4   5   9   0   1   8   7   8   1  10   7   1   7  10  6 )
  "2,3,6 " ( 0   1   9   6   7  11   2   3  10   5  10   3   8   5   3   5   8  4 )
  "3,4,5 " ( 6   5  10   0   3   8   9   2   1   2   9   4   2   4  11   7  11  4 ))

(define-mc-table +mc-tiling-13.5.2+ (2 4 30)
  "tiling table for case 13.5.2

For each of the case above, the specific triangulation of the edge
intersection points is given.
When a case is ambiguous, there is an auxiliary table that contains
the face number to test and the tiling table contains the specific
triangulations depending on the results
A minus sign means to invert the result of the test."
  "165: 0,    2,       5,    7,  " ()
  "1,2,5 " (1   0   9   7   4   8   7   8   3   7   3  11   2  11   3  11   2  10  11  10   6   5   6  10   6   5   7   4   7  5 )
  "1,4,6 " (7   4   8  11   3   2   6  11   2  10   6   2   6  10   5   9   5  10   1   9  10   9   1   0   2   0   1   0   2  3 )
  "2,3,6 " (5   6  10   9   1   0   4   9   0   8   4   0   4   8   7  11   7   8   3  11   8  11   3   2   0   2   3   2   0  1 )
  "3,4,5 " (3   2  11   5   6  10   5  10   1   5   1   9   0   9   1   9   0   8   9   8   4   4   8   7   4   7   5   6   5  7 )
  " 90:    1,    3, 4,    6,     " ()
  "1,2,5 " (2   1  10   4   5   9   4   9   0   4   0   8   3   8   0   8   3  11   8  11   7   6   7  11   7   6   4   5   4  6 )
  "1,4,6 " (4   5   9   8   0   3   7   8   3  11   7   3   7  11   6  10   6  11   2  10  11  10   2   1   3   1   2   1   3  0 )
  "2,3,6 " (6   7  11  10   2   1   5  10   1   9   5   1   5   9   4   8   4   9   0   8   9   8   0   3   1   3   0   3   1  2 )
  "3,4,5 " (0   3   8   6   7  11   6  11   2   6   2  10   1  10   2  10   1   9  10   9   5   5   9   4   5   4   6   7   6  4 ))

(define-mc-table +mc-tiling-14+ (12 12)
  "tiling table for case 14

For each of the case above, the specific triangulation of the edge
intersection points is given.
When a case is ambiguous, there is an auxiliary table that contains
the face number to test and the tiling table contains the specific
triangulations depending on the results
A minus sign means to invert the result of the test."
  " 71: 0, 1, 2,          6,     " ( 5   9   8   5   8   2   5   2   6   3   2   8 )
  " 43: 0, 1,    3,    5,        " ( 2   1   5   2   5   8   2   8  11   4   8   5 )
  "147: 0, 1,       4,       7,  " ( 9   4   6   9   6   3   9   3   1  11   3   6 )
  " 29: 0,    2, 3, 4,           " ( 1  11  10   1   4  11   1   0   4   7  11   4 )
  "201: 0,       3,       6, 7,  " ( 8   2   0   8   5   2   8   7   5  10   2   5 )
  "113: 0,          4, 5, 6,     " ( 0   7   3   0  10   7   0   9  10   6   7  10 )
  "142:    1, 2, 3,          7,  " ( 0   3   7   0   7  10   0  10   9   6  10   7 )
  " 54:    1, 2,    4, 5,        " ( 8   0   2   8   2   5   8   5   7  10   5   2 )
  "226:    1,          5, 6, 7,  " ( 1  10  11   1  11   4   1   4   0   7   4  11 )
  "108:       2, 3,    5, 6,     " ( 9   6   4   9   3   6   9   1   3  11   6   3 )
  "212:       2,    4,    6, 7,  " ( 2   5   1   2   8   5   2  11   8   4   5   8 )
  "184:          3, 4, 5,    7,  " ( 5   8   9   5   2   8   5   6   2   3   8   2 ))

;;;** Code

(defmacro do-grid-cubes/mc ((indices points origin spacing dimensions) &body body)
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
                 do (setf (aref corners 0) ,x1 (aref corners 1) ,y1 (aref corners 2) ,z1
                          (aref corners 3) ,x2 (aref corners 4) ,y1 (aref corners 5) ,z1
                          (aref corners 6) ,x1 (aref corners 7) ,y2 (aref corners 8) ,z1
                          (aref corners 9) ,x2 (aref corners 10) ,y2 (aref corners 11) ,z1
                          (aref corners 12) ,x1 (aref corners 13) ,y1 (aref corners 14) ,z2
                          (aref corners 15) ,x2 (aref corners 16) ,y1 (aref corners 17) ,z2
                          (aref corners 18) ,x1 (aref corners 19) ,y2 (aref corners 20) ,z2
                          (aref corners 21) ,x2 (aref corners 22) ,y2 (aref corners 23) ,z2
                          (aref indices 0) ,i0
                          (aref indices 1) (+ ,i0 1)
                          (aref indices 2) (+ ,i0 ,nc)
                          (aref indices 3) (+ ,i0 1 ,nc)
                          (aref indices 4) ,i4
                          (aref indices 5) (+ ,i4 1)
                          (aref indices 6) (+ ,i4 ,nc)
                          (aref indices 7) (+ ,i4 1 ,nc))
                    ;; FIXME The locally position can't declare other args.
                    (locally ,@body)
                    (incf ,i0)
                    (when (>= (incf ,c) (1- ,nc))
                      (incf ,i0)
                      (setf ,c 0)
                      (when (>= (incf ,r) (1- ,nr))
                        (incf ,i0 ,nc)
                        (setf ,r 0))))))))

(declaim (ftype (function ((simple-array double-float (*))
                           mesh:uniform-mesh double-float)
                          (values (simple-array double-float (*))
                                  (simple-array array-index (*)) &optional))
                polygonize/mc))
#+(or)
(defun polygonize/mc (field grid isovalue)
  (declare (optimize speed))
  (let* ((vertices (make-array (* 6 65536) :element-type 'double-float :adjustable t :fill-pointer 0))
         (triangles (make-array (* 3 65536) :element-type 'array-index :adjustable t :fill-pointer 0))
         (origin (mesh:origin grid))
         (spacing (mesh:spacing grid))
         (dimensions (mesh:dimensions grid))
         (lut-entry 0)
         (nc (aref dimensions 0))
         (nr (aref dimensions 1))
         (ns (aref dimensions 2))
         (nc*nr (* nc nr))
         (grid-total-size (* nc*nr ns))
         (x-verts (make-array grid-total-size :element-type 'fixnum :initial-element -1))
         (y-verts (make-array grid-total-size :element-type 'fixnum :initial-element -1))
         (z-verts (make-array grid-total-size :element-type 'fixnum :initial-element -1))
         (cube (make-array 8 :element-type 'double-float))
         (case -1)
         (config -1)
         (subconfig -1))
    (declare ((vector double-float) vertices)
             ((vector array-index) triangles)
             ((simple-array double-float (3)) origin spacing)
             ((simple-array array-length (3)) dimensions)
             ((signed-byte 8) lut-entry)
             (array-length nc*nr grid-total-size))
    (macrolet ((epsilonf (place)
                 `(when (< (abs ,place) double-float-epsilon)
                    (setf ,place double-float-epsilon)))
               (grad (coord c r s &environment env)
                 (assert (constantp coord env))
                 (let ((coord (eval coord)))
                   (a:once-only (c r s)
                     (multiple-value-bind (i n-1) (ecase coord
                                                    (x (values c '(1- nc)))
                                                    (y (values r '(1- nr)))
                                                    (z (values s '(1- ns))))
                       (let ((mid `(get-data ,c ,r ,s))
                             (fwd `(get-data
                                    ,(if (eq coord 'x) `(1+ ,c) c)
                                    ,(if (eq coord 'y) `(1+ ,r) r)
                                    ,(if (eq coord 'z) `(1+ ,s) s)))
                             (bwd `(get-data
                                    ,(if (eq coord 'x) `(1- ,c) c)
                                    ,(if (eq coord 'y) `(1- ,r) r)
                                    ,(if (eq coord 'z) `(1- ,s) s))))
                         `(cond ((<= ,i 0) (- ,fwd ,mid))
                                ((>= ,i ,n-1) (- ,mid ,bwd))
                                (t (* 1/2 (- ,fwd ,bwd)))))))))
               (add-vert (coord c r s cube-index &environment env)
                 (assert (constantp coord env))
                 (let ((coord (eval coord)))
                   (a:once-only (c r s)
                     (a:with-gensyms (i u)
                       (let ((cf `(coerce ,c 'double-float))
                             (rf `(coerce ,r 'double-float))
                             (sf `(coerce ,s 'double-float)))
                         (flet ((fwd-is ()
                                   (ecase coord
                                     (x `((1+ ,c) ,r ,s))
                                     (y `(,c (1+ ,r) ,s))
                                     (z `(,c ,r (1+ ,s))))))
                           `(let ((,i (length vertices))
                                  (,u (/ (aref cube 0) (- (aref cube 0) (aref cube ,cube-index)))))
                              (adjust-vertices)
                              (setf (aref vertices (+ ,i 0)) ,(if (eq coord 'x) `(+ ,cf ,u) cf)
                                    (aref vertices (+ ,i 1)) ,(if (eq coord 'y) `(+ ,rf ,u) rf)
                                    (aref vertices (+ ,i 2)) ,(if (eq coord 'z) `(+ ,sf ,u) sf)
                                    (aref vertices (+ ,i 3))
                                    (a:lerp ,u (x-grad ,c ,r ,s) (x-grad ,@(fwd-is)))
                                    (aref vertices (+ ,i 4))
                                    (a:lerp ,u (y-grad ,c ,r ,s) (y-grad ,@(fwd-is)))
                                    (aref vertices (+ ,i 5))
                                    (a:lerp ,u (z-grad ,c ,r ,s) (z-grad ,@(fwd-is))))
                              ;; FIXME (and check other places to simplify)
                              (cesogen/proximity::nvnormalize* vertices :start (+ ,i 3))
                              ,i))))))))
      (labels ((adjust-vertices ()
                 (progn
                   (let ((pointer (+ 6 (fill-pointer vertices))))
                     (cond ((< pointer (array-total-size vertices))
                            (incf (fill-pointer vertices) 6))
                           (t (let ((extension (min (length vertices)
                                                    (- array-dimension-limit (length vertices)))))
                                (setf vertices (adjust-array vertices (the array-length
                                                                           (+ (length vertices) extension))
                                                             :fill-pointer pointer))))))))
               (row-major-index (c r s) (+ c (the array-index (* r nc)) (the array-index (* s nc*nr))))
               (field (c r s) (aref field (row-major-index c r s)))
               (x-vert (c r s) (aref x-verts (row-major-index c r s)))
               (y-vert (c r s) (aref y-verts (row-major-index c r s)))
               (z-vert (c r s) (aref z-verts (row-major-index c r s)))
               ((setf x-vert) (val c r s) (setf (aref x-verts (row-major-index c r s)) val))
               ((setf y-vert) (val c r s) (setf (aref y-verts (row-major-index c r s)) val))
               ((setf z-vert) (val c r s) (setf (aref z-verts (row-major-index c r s)) val))
               (x-grad (c r s) (grad 'x c r s))
               (y-grad (c r s) (grad 'y c r s))
               (z-grad (c r s) (grad 'z c r s))
               (add-x-vert (c r s) (add-vert 'x c r s 1))
               (add-y-vert (c r s) (add-vert 'y c r s 3))
               (add-z-vert (c r s) (add-vert 'z c r s 4))
               (add-c-vert (c r s)
                 (let ((i (length vertices))
                       (u 0d0))
                   (adjust-vertices)
                   (flet ((add-vert (vid)
                            (unless (eql -1 vid)
                              (incf u)
                              ;; FIXME Need to (* 6 vid)?
                              (loop for i from i for vid from vid repeat 6 do
                                (incf (aref vertices i) (aref vertices vid))))))
                     (declare (inline add-vert))
                     (add-vert (x-vert c r s))
                     (add-vert (y-vert (1+ c) r s))
                     (add-vert (x-vert c (1+ r) s))
                     (add-vert (y-vert c r s))
                     (add-vert (x-vert c r (1+ s)))
                     (add-vert (y-vert (1+ c) r (1+ s)))
                     (add-vert (x-vert c (1+ r) (1+ s)))
                     (add-vert (y-vert c r (1+ s)))
                     (add-vert (z-vert c r s))
                     (add-vert (z-vert (1+ c) r s))
                     (add-vert (z-vert (1+ c) (1+ r) s))
                     (add-vert (z-vert c (1+ r) s))
                     (cesogen/proximity::divf (aref vertices (+ i 0)) u)
                     (cesogen/proximity::divf (aref vertices (+ i 1)) u)
                     (cesogen/proximity::divf (aref vertices (+ i 2)) u)
                     (cesogen/proximity::nvnormalize* vertices :start (+ i 3))
                     i)))
               (add-triangle (tri n v12)
                 (let ((tv (make-array 3 :element-type 'fixnum)))
                   (loop for i below (* 3 n) do
                     (case (aref tri i)
                       (0 (aref tv (mod i 3)) ))))))
        (declare (inline row-major-index field (setf x-vert)))
        ;; Compute the intersection points
        (loop for s below ns do
          (loop for r below nr do
            (loop for c below nc do
              (setf (aref cube 0) (- (field c r s) isovalue)
                    (aref cube 1) (if (>= c (1- nc)) (aref cube 0)
                                      (- (field (1+ c) r s) isovalue))
                    (aref cube 3) (if (>= r (1- nr)) (aref cube 0)
                                      (- (field c (1+ r) s) isovalue))
                    (aref cube 4) (if (>= s (1- ns)) (aref cube 0)
                                      (- (field c r (1+ s)) isovalue)))
              (epsilonf (aref cube 0))
              (epsilonf (aref cube 1))
              (epsilonf (aref cube 3))
              (epsilonf (aref cube 4))
              (cond ((minusp (aref cube 0))
                     (cond ((plusp (aref cube 1)) (setf (x-vert c r s) (add-x-vert c r s)))
                           ((plusp (aref cube 3)) (setf (y-vert c r s) (add-y-vert c r s)))
                           ((plusp (aref cube 4)) (setf (z-vert c r s) (add-z-vert c r s)))))
                    (t
                     (cond ((minusp (aref cube 1)) (setf (x-vert c r s) (add-x-vert c r s)))
                           ((minusp (aref cube 3)) (setf (y-vert c r s) (add-y-vert c r s)))
                           ((minusp (aref cube 4)) (setf (z-vert c r s) (add-z-vert c r s)))))))))
        ;; Main algorithm
        (loop for s below (1- (aref dimensions 2)) do
          (loop for r below (1- (aref dimensions 1)) do
            (loop for c below (1- (aref dimensions 0)) do
              (setf lut-entry 0)
              (loop for p below 8 do
                (setf (aref cube p) (- (field (+ c (logand (logxor p (ash p -1)) 1))
                                              (+ r (logand (ash p -1) 1))
                                              (+ s (logand (ash p -2) 1)))
                                       isovalue))
                (epsilonf (aref cube p))
                (when (plusp (aref cube p))
                  (incf lut-entry (ash 1 p))))
              ;; FIXME Need to be able to access the indices more easily.
              (let ((v12 -1))
                (setf case (aref +mc-cases+ lut-entry 0)
                      config (aref +mc-cases+ lut-entry 1)
                      subconfig 0)
                (case case
                  (0)
                  (1 (add-triangle (aref +mc-tiling-1+ config) 1))
                  (2 (add-triangle (aref +mc-tiling-1+ config) 2))
                  (3 (cond ((test-face (aref +mc-test-3+ config))
                            (add-triangle (aref +mc-tiling-3.2+ config) 4))
                           (t (add-triangle (aref +mc-tiling-3.1+ config) 2))))
                  (4 (cond ((test-interior (aref +mc-test-4+ config))
                            (add-triangle (aref +mc-tiling-4.1+ config) 2))
                           (t (add-triangle (aref +mc-tiling-4.2+ config) 6))))
                  (5 (add-triangle (aref +mc-tiling-5+ config) 3))
                  (6 (cond ((test-face (aref +mc-test-6+ config 0))
                            (add-triangle (aref +mc-tiling-6.2+ config) 5))
                           ((test-interior (aref +mc-test-6+ config 1))
                            (add-triangle (aref +mc-tiling-6.1.1+ config) 3))
                           (t (setf v12 (add-c-vertex))
                              (add-triangle (aref +mc-tiling-6.1.2+ config) 9 v12))))
                  ;; HERE
                  )))))))
    ;; FIXME Make a mesh.
    (values (copy-seq vertices) (copy-seq triangles))))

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
