;;;; proximity.lisp — Proximity queries
;;;;
;;;; SPDX-FileCopyrightText: Copyright (c) 2022-2024 Paul A. Patience <paul@apatience.com>
;;;; SPDX-License-Identifier: MIT
;;;;
;;;; The bounding volume hierarchy built for the proximity queries and the
;;;; calculation of point-to-triangle distance are ports to CL of the
;;;; TriangleMeshDistance C++ library [1], written by Jose Antonio
;;;; Fernández Fernández and licensed under the MIT license (Expat).
;;;;
;;;; [1] https://github.com/InteractiveComputerGraphics/TriangleMeshDistance

;;;* Package definition

(uiop:define-package #:cesogen/proximity
  (:documentation "Proximity queries.
See @CESOGEN-PROXIMITY.")
  (:use #:common-lisp)
  (:local-nicknames (#:mesh #:cesogen/mesh)
                    (#:a #:alexandria))
  (:import-from #:numpy-file-format)
  (:import-from #:pathname-utils)
  (:import-from #:alexandria #:array-length)
  (:import-from #:mgl-pax #:defsection #:section))
(in-package #:cesogen/proximity)

;;;* Documentation

(defsection @cesogen-proximity (:title "Proximity queries")
  "The CESOGEN/PROXIMITY package provides the SIGNED-DISTANCE-FUNCTION
function, which calculates the signed distance function of a triangle mesh."
  (@proximity-distance-function section)
  (@proximity-mesh section)
  (@proximity-conditions section)
  (@proximity-references section))

(defsection @proximity-references (:title "References")
  "The following are some helpful references with an accompanying
description of each:

- TriangleMeshDistance C++ library by Jose Antonio Fernández Fernández,
  available at
  <https://github.com/InteractiveComputerGraphics/TriangleMeshDistance>.
  [CESOGEN/PROXIMITY][package] contains a port of some parts of this
  library.
  (TriangleMeshDistance is also licensed under the Expat license, which
  SPDX refers to as the MIT license.)

- “Generating Signed Distance Fields From Triangle Meshes” by Jakob
  Andreas Bærentzen and Henrik Aanæs, 2002; available online at
  <https://www2.imm.dtu.dk/pubdb/edoc/imm1289.pdf>.
  [CESOGEN/PROXIMITY][package] uses the method described therein to
  determine the sign of the distance.

- “Signed Distance Computation Using the Angle Weighted Pseudonormal” by
  Jakob Andreas Bærentzen and Henrik Aanæs, 2005; available online at
  <https://backend.orbit.dtu.dk/ws/files/3977815/B%C3%A6rentzen.pdf>.
  This article seems similar to the one above, but I have not read it
  \(nor have I read the one above).")

;;;* Implementation
;;;** Helpers

(deftype array-index ()
  '(unsigned-byte 32))

;;;** Vector operations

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

(defmacro vdot (v1 v2 &key (start1 0) (start2 0))
  (a:once-only (v1 v2 start1 start2)
    `(dot
      (aref ,v1 (+ ,start1 0))
      (aref ,v1 (+ ,start1 1))
      (aref ,v1 (+ ,start1 2))
      (aref ,v2 (+ ,start2 0))
      (aref ,v2 (+ ,start2 1))
      (aref ,v2 (+ ,start2 2)))))

(defmacro cross (x1 y1 z1 x2 y2 z2)
  "Compute the cross product of #(X1 Y1 Z1) and #(X2 Y2 Z2)."
  (a:once-only (x1 y1 z1 x2 y2 z2)
    `(values (- (* ,y1 ,z2) (* ,z1 ,y2))
             (- (* ,z1 ,x2) (* ,x1 ,z2))
             (- (* ,x1 ,y2) (* ,y1 ,x2)))))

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

(defmacro vnormalize-into* (out v &key (out-start 0) (start 0))
  "Normalize V except if its norm is zero."
  (a:once-only (out v out-start start)
    (a:with-gensyms (norm)
      ;; TODO Find a better constant?
      ;; TODO Test if this is actually faster.
      ;; If so, then can update nvnormalize*.
      #+(or)
      `(progn
         (cond ((and (< (abs (aref ,v (+ ,start 0))) #.(sqrt least-positive-double-float))
                     (< (abs (aref ,v (+ ,start 1))) #.(sqrt least-positive-double-float))
                     (< (abs (aref ,v (+ ,start 2))) #.(sqrt least-positive-double-float)))
                (setf (aref ,out (+ ,out-start 0)) 0d0
                      (aref ,out (+ ,out-start 1)) 0d0
                      (aref ,out (+ ,out-start 2)) 0d0))
               (t
                (let ((,norm (vnorm ,v :start ,start)))
                  (setf (aref ,out (+ ,out-start 0)) (/ (aref ,v (+ ,start 0)) ,norm)
                        (aref ,out (+ ,out-start 1)) (/ (aref ,v (+ ,start 1)) ,norm)
                        (aref ,out (+ ,out-start 2)) (/ (aref ,v (+ ,start 2)) ,norm)))))
         ,out)
      ;; #+(or)
      `(let ((,norm (vnorm ,v :start ,start)))
         (cond ((zerop ,norm)
                (vreplace ,out ,v :start1 ,out-start :start2 ,start))
               (t
                (setf (aref ,out (+ ,out-start 0)) (/ (aref ,v (+ ,start 0)) ,norm)
                      (aref ,out (+ ,out-start 1)) (/ (aref ,v (+ ,start 1)) ,norm)
                      (aref ,out (+ ,out-start 2)) (/ (aref ,v (+ ,start 2)) ,norm))))
         ,out))))

;;; The macro is required for it to be faster than isorfgen/vector.
(defmacro vsqdist (v1 v2 &key (start1 0) (start2 0))
  (a:once-only (v1 v2 start1 start2)
    `(sqnorm
      (- (aref ,v1 (+ ,start1 0)) (aref ,v2 (+ ,start2 0)))
      (- (aref ,v1 (+ ,start1 1)) (aref ,v2 (+ ,start2 1)))
      (- (aref ,v1 (+ ,start1 2)) (aref ,v2 (+ ,start2 2))))))

(defmacro vdist (v1 v2 &key (start1 0) (start2 0))
  `(sqrt (vsqdist ,v1 ,v2 :start1 ,start1 :start2 ,start2)))

(defmacro vtriangle-angle* (v1 v2 v3 &key (start1 0) (start2 0) (start3 0))
  "Return the interior angle at vertex V1 of triangle V1-V2-V3.
Angles beyond pi/2 are subtracted from pi, so that the result is within
\\[0, pi/2\\]."
  (a:once-only (v1 v2 v3 start1 start2 start3)
    (a:with-gensyms (x1 y1 z1 x2 y2 z2)
      `(let ((,x1 (- (aref ,v2 (+ ,start2 0)) (aref ,v1 (+ ,start1 0))))
             (,y1 (- (aref ,v2 (+ ,start2 1)) (aref ,v1 (+ ,start1 1))))
             (,z1 (- (aref ,v2 (+ ,start2 2)) (aref ,v1 (+ ,start1 2))))
             (,x2 (- (aref ,v3 (+ ,start3 0)) (aref ,v1 (+ ,start1 0))))
             (,y2 (- (aref ,v3 (+ ,start3 1)) (aref ,v1 (+ ,start1 1))))
             (,z2 (- (aref ,v3 (+ ,start3 2)) (aref ,v1 (+ ,start1 2)))))
         (acos (a:clamp (abs (/ (dot ,x1 ,y1 ,z1 ,x2 ,y2 ,z2)
                                (sqrt (* (sqnorm ,x1 ,y1 ,z1)
                                         (sqnorm ,x2 ,y2 ,z2)))))
                        0d0 1d0))))))

(defmacro vtriangle-normal-into (out v1 v2 v3 &key (out-start 0) (start1 0) (start2 0) (start3 0))
  "Compute the surface normal of triangle V1-V2-V3."
  (a:once-only (out v1 v2 out-start start1 start2)
    (a:with-gensyms (x y z)
      `(multiple-value-bind (,x ,y ,z)
           (cross (- (aref ,v2 (+ ,start2 0)) (aref ,v1 (+ ,start1 0)))
                  (- (aref ,v2 (+ ,start2 1)) (aref ,v1 (+ ,start1 1)))
                  (- (aref ,v2 (+ ,start2 2)) (aref ,v1 (+ ,start1 2)))
                  (- (aref ,v3 (+ ,start3 0)) (aref ,v1 (+ ,start1 0)))
                  (- (aref ,v3 (+ ,start3 1)) (aref ,v1 (+ ,start1 1)))
                  (- (aref ,v3 (+ ,start3 2)) (aref ,v1 (+ ,start1 2))))
         (setf (aref ,out (+ ,out-start 0)) ,x
               (aref ,out (+ ,out-start 1)) ,y
               (aref ,out (+ ,out-start 2)) ,z)
         (nvnormalize ,out :start ,out-start)))))

(declaim (ftype (function ((simple-array double-float (*))
                           (simple-array double-float (*))
                           (simple-array double-float (*))
                           (simple-array double-float (*))
                           &key
                           (:start1 fixnum) (:start2 fixnum)
                           (:start3 fixnum) (:start4 fixnum))
                          (values (double-float 0d0)
                                  (member v0 v1 v2 e01 e02 e12 f) &optional))
                vsqdist-triangle))
(declaim (inline vsqdist-triangle))
(defun vsqdist-triangle (v1 v2 v3 v4 &key (start1 0) (start2 0) (start3 0) (start4 0))
  "Compute the squared distance from point V1 to triangle V2-V3-V4.
Fill V1 with the coordinates of the nearest point on the triangle, and
return the squared distance and nearest triangle entity as multiple
values.

The triangle entity is 'V0, 'V1, 'V2, 'E01, 'E02, 'E12 or 'F.
The numbers are the zero-based indices of the vertices in the face
\(unlike the :STARTN arguments the function accepts)."
  (declare (optimize speed))
  ;; This algorithm is a refactored port of TriangleMeshDistance's
  ;; tmd::point_triangle_sq_unsigned function [1].
  ;;
  ;; [1]: https://github.com/InteractiveComputerGraphics/TriangleMeshDistance/blob/v1.0.0/TriangleMeshDistance/include/tmd/TriangleMeshDistance.h#L546-L802
  (let ((diff (make-array 3 :element-type 'double-float :initial-contents
                          (list (- (aref v2 (+ start2 0)) (aref v1 (+ start1 0)))
                                (- (aref v2 (+ start2 1)) (aref v1 (+ start1 1)))
                                (- (aref v2 (+ start2 2)) (aref v1 (+ start1 2))))))
        (edge0 (make-array 3 :element-type 'double-float :initial-contents
                           (list (- (aref v3 (+ start3 0)) (aref v2 (+ start2 0)))
                                 (- (aref v3 (+ start3 1)) (aref v2 (+ start2 1)))
                                 (- (aref v3 (+ start3 2)) (aref v2 (+ start2 2))))))
        (edge1 (make-array 3 :element-type 'double-float :initial-contents
                           (list (- (aref v4 (+ start4 0)) (aref v2 (+ start2 0)))
                                 (- (aref v4 (+ start4 1)) (aref v2 (+ start2 1)))
                                 (- (aref v4 (+ start4 2)) (aref v2 (+ start2 2)))))))
    (declare ((simple-array double-float (3)) diff edge0 edge1)
             (dynamic-extent diff edge0 edge1))
    (let* ((a00 (vdot edge0 edge0))
           (a01 (vdot edge0 edge1))
           (a11 (vdot edge1 edge1))
           (b0 (vdot diff edge0))
           (b1 (vdot diff edge1))
           (c (vdot diff diff))
           (det (abs (- (* a00 a11) (* a01 a01))))
           (r (- (* a01 b1) (* a11 b0)))
           (s (- (* a01 b0) (* a00 b1))))
      (let ((d2 -1d0)
            (nearest-entity 'f))
        (tagbody
           (if (<= (+ r s) det)
               (cond
                 ((minusp r)
                  (cond
                    ((or (not (minusp s))
                         (not (minusp b0)))
                     (cond
                       ((not (minusp b1)) (go v0))
                       ((>= (- b1) a11) (go v2))
                       (t (go e02))))
                    ((>= (- b0) a00) (go v1))
                    (t (go e01))))
                 ((minusp s)
                  (cond ((not (minusp b0)) (go v0))
                        ((>= (- b0) a00) (go v1))
                        (t (go e01))))
                 (t (let ((inv-det (/ det)))
                      (setf r (* r inv-det)
                            s (* s inv-det))
                      (go f))))
               (if (not (minusp s))
                   (let ((tmp0 (+ a01 b0)) (tmp1 (+ a11 b1)))
                     (cond ((> tmp1 tmp0)
                            (let ((numer (- tmp1 tmp0))
                                  (denom (+ a00 (* -2 a01) a11)))
                              (cond ((>= numer denom) (go v1))
                                    (t (setf r (/ numer denom) s (- 1 r))
                                       (go e12)))))
                           ((or (not (minusp r))
                                (not (plusp tmp1))) (go v2))
                           ((not (minusp b1)) (go v0))
                           (t (go e02))))
                   (let ((tmp0 (+ a01 b1)) (tmp1 (+ a00 b0)))
                     (cond ((> tmp1 tmp0)
                            (let ((numer (- tmp1 tmp0))
                                  (denom (+ a00 (* -2 a01) a11)))
                              (cond ((>= numer denom) (go v2))
                                    (t (setf s (/ numer denom) r (- 1 s))
                                       (go e12)))))
                           ((not (plusp tmp1)) (go v1))
                           ((not (minusp b0)) (go v0))
                           (t (go e01))))))
         v0
           (setf nearest-entity 'v0 d2 c)
           (vreplace v1 v2 :start1 start1 :start2 start2)
           (go out)
         v1
           (setf nearest-entity 'v1 d2 (+ a00 (* 2 b0) c))
           (vreplace v1 v3 :start1 start1 :start2 start3)
           (go out)
         v2
           (setf nearest-entity 'v2 d2 (+ a11 (* 2 b1) c))
           (vreplace v1 v4 :start1 start1 :start2 start4)
           (go out)
         e01
           (setf nearest-entity 'e01 s 0d0 r (/ (- b0) a00) d2 (+ (* b0 r) c))
           (go point)
         e02
           (setf nearest-entity 'e02 r 0d0 s (/ (- b1) a11) d2 (+ (* b1 s) c))
           (go point)
         e12
           (setf nearest-entity 'e12)
         f
           (setf d2 (+ (* r (+ (* a00 r) (* a01 s) (* 2 b0)))
                       (* s (+ (* a01 r) (* a11 s) (* 2 b1))) c))
         point
           (setf (aref v1 (+ start1 0))
                 (+ (aref v2 (+ start2 0)) (* r (aref edge0 0)) (* s (aref edge1 0)))
                 (aref v1 (+ start1 1))
                 (+ (aref v2 (+ start2 1)) (* r (aref edge0 1)) (* s (aref edge1 1)))
                 (aref v1 (+ start1 2))
                 (+ (aref v2 (+ start2 2)) (* r (aref edge0 2)) (* s (aref edge1 2))))
         out)
        (values (max d2 0d0)            ; numerical round-off error
                nearest-entity)))))

;;;** Conditions

(defsection @proximity-conditions (:title "Conditions")
  "All [CESOGEN/PROXIMITY][package] errors are subtypes of PROXIMITY-ERROR."
  (proximity-error condition))

(define-condition proximity-error (error) ()
  (:documentation "Superclass for all CESOGEN/PROXIMITY errors."))

(define-condition mesh-is-not-watertight (proximity-error) ()
  (:documentation "Superclass for all errors related to the non-watertightness of a mesh."))

(define-condition mesh-contains-single-edge (mesh-is-not-watertight) ()
  (:documentation "Signaled when a mesh contains a single edge."))

(define-condition mesh-contains-triple-edge (mesh-is-not-watertight) ()
  (:documentation "Signaled when a mesh contains a triple edge."))

;;;** Proximity mesh

(defsection @proximity-mesh (:title "Proximity mesh")
  "[CESOGEN/PROXIMITY][package] builds a proximity mesh behind the scenes
to speed up distance calculations, which is based on a sphere bounding
volume hierarchy (BVH).")

;;; Struct required because the triangles get sorted.
(defstruct triangle
  vertices
  id)
;;; TODO test?
;;; Could just have triangle-verts and triangle-ids.
;;; In two vectors.
;;; But that would make lookups in cache, no?
;;; But with a struct in array, it means allocate struct in the array, vs
;;; just flat simple-vector, just extends it, no more allocation, just
;;; boxing the numbers.

;;; FIXME Need to fix descriptions of FACES vectors.
;;; They're NOT indices into VERTICES; they are vertex indices.

;;; TMD accepts any float but acts on doubles.
;;; I could do something similar.
;;; And eventually extend.

;;; root-bv is useless.
;;; the pseudonormals are only for signed-distance, i.e., if you want the
;;; closest point, then you don't even need them.
;;; nor for unsigned distance.
;;;
;;; mesh-bounding-volume-hierarchy -> faces vertices tree-indices tree-spheres

(defconstant +sphere-center-offset+ 0)
(defconstant +sphere-radius-offset+ 3)
(defconstant +sphere-length+ 4)

;;; Doesn't copy faces and vertices, because user can copy them if they
;;; decide.
;;; Or rather, I should copy, so that I can make smaller.
;;;
;;; TODO Fix docstring in stl writer.
;;; FIXME When faces len 0?
;;; TODO Should we warn on malformed faces, or just drop excess?
;;; After all, we're not checking if the indices of faces are correct.
;;; Though that would result in a crash, and ignoring excess elements would not.
;;; TODO Make clearer? Maybe always use vo for vertex offset.
;;;
;;; Ugh I may as well give a good description.
;;; That will be my contribution...
;;; Since it's not a straightforward algorithm.
;;; Then again, it's a textbook algorithm...

(declaim (ftype (function ((simple-array double-float (*))
                           (simple-array array-index (*))
                           t)
                          (values (simple-array double-float (*))
                                  (simple-array fixnum (*))
                                  (or null (simple-array double-float (*)))
                                  (or null (simple-array double-float (*)))
                                  (or null (simple-array double-float (*)))
                                  &optional))
                make-bvh))
(defun make-bvh (vertices faces want-sign)
  (declare (optimize speed)
           ;; For some reason, vtriangle-angle* cannot determine
           ;; the type of VERTICES even though it's declared in the
           ;; FTYPE.
           ;; Declare FACES just in case.
           ;;
           ;; TODO Confirm if this is the case.
           ((simple-array double-float (*)) vertices)
           ((simple-array array-index (*)) faces))
  ;; N triangles means a maximum of N leaves, N/2 parents, etc., for a
  ;; total of 2N-1 nodes [1].
  ;;
  ;; [1]: https://jacco.ompf2.com/2022/04/13/how-to-build-a-bvh-part-1-basics/
  (let* ((total-num-triangles (floor (length faces) 3))
         (spheres (make-array (* 8 (- (* 2 total-num-triangles) 1)) :element-type 'double-float
                              ;; :adjustable t :fill-pointer 0
                              ))
         (bvh-indices (make-array (* 2 (- (* 2 total-num-triangles) 1)) :element-type 'fixnum
                                                                        :initial-element -1
                              ;; :adjustable t :fill-pointer 0
                                                                        )))
    ;; This part is a port of the logic of TriangleMeshDistance's
    ;; tmd::TriangleMeshDistance::_build_tree function [1]; this
    ;; implementation uses flat vectors for the spheres (bounding
    ;; volumes) and indices thereof constituting the nodes, because
    ;; struct cannot be stored unboxed in CL arrays.
    ;; TODO Complete this comment, and maybe others.
    ;;
    ;; [1]: https://github.com/InteractiveComputerGraphics/TriangleMeshDistance/blob/v1.0.0/TriangleMeshDistance/include/tmd/TriangleMeshDistance.h#L425-L494
    (let ((root-bv (make-array 4 :element-type 'double-float))
          (bvh-idx-off 0)
          (tris (let ((tris (make-array total-num-triangles))
                      (a (make-array 9 :element-type 'double-float)))
                  (loop with i = 0 for k below (length tris) do
                    (vreplace a vertices :start1 0 :start2 (* 3 (aref faces i))) (incf i)
                    (vreplace a vertices :start1 3 :start2 (* 3 (aref faces i))) (incf i)
                    (vreplace a vertices :start1 6 :start2 (* 3 (aref faces i))) (incf i)
                    (setf (svref tris k) (make-triangle :vertices (copy-seq a) :id k)))
                  tris)))
      (declare ((simple-array double-float (4)) root-bv)
               (dynamic-extent root-bv)
               (fixnum bvh-idx-off)
               (simple-vector tris))
      (labels ((rec (nid sphere-start tri-start tri-end)
                 (declare (fixnum nid tri-start tri-end))
                 (let* ((ntris (- tri-end tri-start))
                        (spheres (if sphere-start spheres root-bv))
                        (sphere-start (or sphere-start 0)))
                   (declare (fixnum ntris))
                   (symbol-macrolet ((sphere-x (aref spheres (+ sphere-start 0)))
                                     (sphere-y (aref spheres (+ sphere-start 1)))
                                     (sphere-z (aref spheres (+ sphere-start 2)))
                                     (sphere-r (aref spheres (+ sphere-start 3))))
                     (case ntris
                       (0 (error "Empty leaf."))
                       (1 (let ((tri (svref tris tri-start)))
                            (declare #+sbcl (sb-ext:muffle-conditions sb-ext:compiler-note))
                            (setf (aref bvh-indices (1+ nid)) (triangle-id tri))
                            (let ((tri-verts (triangle-vertices tri)))
                              (declare ((simple-array double-float (9)) tri-verts))
                              ;; Should be already 0.
                              ;; TODO ??
                              ;; What does this comment mean?
                              ;; Does it mean that that's why we are setting
                              ;; the bvh-sphere instead of adding to it?
                              (setf sphere-x
                                    (/ (+ (aref tri-verts 0) (aref tri-verts 3) (aref tri-verts 6)) 3)
                                    sphere-y
                                    (/ (+ (aref tri-verts 1) (aref tri-verts 4) (aref tri-verts 7)) 3)
                                    sphere-z
                                    (/ (+ (aref tri-verts 2) (aref tri-verts 5) (aref tri-verts 8)) 3)
                                    sphere-r
                                    (max (vdist spheres tri-verts :start1 sphere-start :start2 0)
                                         (vdist spheres tri-verts :start1 sphere-start :start2 3)
                                         (vdist spheres tri-verts :start1 sphere-start :start2 6))))))
                       (otherwise
                        (let ((top (make-array 3 :element-type 'double-float :initial-element
                                               most-negative-double-float))
                              (bot (make-array 3 :element-type 'double-float :initial-element
                                               most-positive-double-float)))
                          (declare (dynamic-extent top bot))
                          (loop for i fixnum from tri-start below tri-end do
                            (let ((tri-verts (triangle-vertices (svref tris i))))
                              (declare ((simple-array double-float (9)) tri-verts))
                              (incf sphere-x
                                    (+ (aref tri-verts 0) (aref tri-verts 3) (aref tri-verts 6)))
                              (incf sphere-y
                                    (+ (aref tri-verts 1) (aref tri-verts 4) (aref tri-verts 7)))
                              (incf sphere-z
                                    (+ (aref tri-verts 2) (aref tri-verts 5) (aref tri-verts 8)))
                              (a:maxf (aref top 0) (aref tri-verts 0) (aref tri-verts 3) (aref tri-verts 6))
                              (a:maxf (aref top 1) (aref tri-verts 1) (aref tri-verts 4) (aref tri-verts 7))
                              (a:maxf (aref top 2) (aref tri-verts 2) (aref tri-verts 5) (aref tri-verts 8))
                              (a:minf (aref bot 0) (aref tri-verts 0) (aref tri-verts 3) (aref tri-verts 6))
                              (a:minf (aref bot 1) (aref tri-verts 1) (aref tri-verts 4) (aref tri-verts 7))
                              (a:minf (aref bot 2) (aref tri-verts 2) (aref tri-verts 5) (aref tri-verts 8))
                              #+(or)
                              (isorfgen/vector:vdo-each-unrolled (j _ tri-verts :stride 3 :length 3)
                                (nv+ spheres tri-verts :start1 center-start :start2 j)
                                (isorfgen/vector:vmax top tri-verts :start2 j :length 3 :out nil)
                                (isorfgen/vector:vmin bot tri-verts :start2 j :length 3 :out nil))))
                          (let ((3*ntris (* 3d0 ntris)))
                            (divf sphere-x 3*ntris)
                            (divf sphere-y 3*ntris)
                            (divf sphere-z 3*ntris))
                          (loop with rsq double-float = 0d0 ; The maximize clause does not start from 0d0.
                                for i fixnum from tri-start below tri-end
                                for tri-verts of-type (simple-array double-float (9))
                                  = (triangle-vertices (svref tris i))
                                do (a:maxf rsq
                                           (vsqdist spheres tri-verts :start1 sphere-start :start2 0)
                                           (vsqdist spheres tri-verts :start1 sphere-start :start2 3)
                                           (vsqdist spheres tri-verts :start1 sphere-start :start2 6))
                                finally (setf sphere-r (sqrt rsq)))
                          #+(or)
                          (loop with rsq double-float = 0d0
                                for i fixnum from tri-start below tri-end
                                do (let ((tri-verts (triangle-vertices (svref tris i))))
                                     (declare ((simple-array double-float (9)) tri-verts))
                                     (declare #+sbcl (sb-ext:muffle-conditions sb-ext:compiler-note))
                                     (setf rsq (max (vsqdist spheres tri-verts :start1 center-start :start2 0)
                                                    (vsqdist spheres tri-verts :start1 center-start :start2 3)
                                                    (vsqdist spheres tri-verts :start1 center-start :start2 6)
                                                    rsq)))
                                finally (setf (aref spheres radius-start) (sqrt rsq)))
                          (let ((split-dim (let ((x (- (aref top 0) (aref bot 0)))
                                                 (y (- (aref top 1) (aref bot 1)))
                                                 (z (- (aref top 2) (aref bot 2))))
                                             (if (> y x)
                                                 (if (> z y) 2 1)
                                                 (if (> z x) 2 0)))))
                            (declare (fixnum split-dim))
                            (stable-sort
                             (the vector (make-array (the fixnum (- tri-end tri-start))
                                                     :displaced-to tris
                                                     :displaced-index-offset tri-start))
                             (lambda (a b)
                               ;; Split-dim only on first vertex
                               (< (aref (the (simple-array double-float (9)) (triangle-vertices a))
                                        split-dim)
                                  (aref (the (simple-array double-float (9)) (triangle-vertices b))
                                        split-dim))))))
                        (let ((tri-mid (+ tri-start (floor (- tri-end tri-start) 2)))
                              (sphere-start (* 4 nid))) ; 4 not 8 because nid is already doubled
                          (declare (fixnum tri-mid sphere-start))
                          ;; Left
                          (incf bvh-idx-off 2)
                          (setf (aref bvh-indices nid) bvh-idx-off)
                          (rec (aref bvh-indices nid) sphere-start tri-start tri-mid)
                          ;; Right
                          (incf bvh-idx-off 2)
                          (incf nid)
                          (incf sphere-start 4)
                          ;; FIXME Not really bvh-indices, actually.
                          (setf (aref bvh-indices nid) bvh-idx-off)
                          (rec (aref bvh-indices nid) sphere-start tri-mid tri-end))))))))
        (declare (dynamic-extent #'rec))
        ;; Root bv doesn't even seem necessary.
        (rec 0 nil 0 (length tris))))
    (let ((spheres (copy-seq spheres))
          (bvh-indices (copy-seq bvh-indices)))
      (declare ((simple-array double-float (*)) spheres)
               ((simple-array fixnum (*)) bvh-indices))
      (unless want-sign
        (return-from make-bvh (values spheres bvh-indices nil nil nil)))
      ;; This part is a port of the part of TriangleMeshDistance's
      ;; tmd::TriangleMeshDistance::_construct function [1] that calculates
      ;; the mesh's pseudonormals.
      ;;
      ;; [1]: https://github.com/InteractiveComputerGraphics/TriangleMeshDistance/blob/v1.0.0/TriangleMeshDistance/include/tmd/TriangleMeshDistance.h#L318-L422
      (let* ((vns (make-array (length vertices) :element-type 'double-float))
             (ens (make-array (* 3 (length faces)) :element-type 'double-float))
             (fns (make-array (length faces) :element-type 'double-float))
             (nverts (floor (length vertices) 3))
             (en-tab (make-hash-table :test 'eql))
             ;; edge counts
             (ec-tab (make-hash-table :test 'eql)))
        (declare ((simple-array double-float (*)) vns ens fns)
                 (fixnum nverts))
        (flet ((add-en (i j fni)
                 (declare (fixnum i j fni))
                 (let* ((key (+ (max i j) (the fixnum (* nverts (min i j)))))
                        (en (gethash key en-tab)))
                   (declare (fixnum key))
                   (cond (en (locally (declare ((simple-array double-float (3)) en))
                               (incf (aref en 0) (aref fns (+ fni 0)))
                               (incf (aref en 1) (aref fns (+ fni 1)))
                               (incf (aref en 2) (aref fns (+ fni 2))))
                             (incf (the fixnum (gethash key ec-tab))))
                         (t (setf (gethash key en-tab)
                                  (make-array 3 :element-type 'double-float
                                                :initial-contents
                                                (list (aref fns (+ fni 0))
                                                      (aref fns (+ fni 1))
                                                      (aref fns (+ fni 2))))
                                  (gethash key ec-tab) 1)))))
               (get-en (i j)
                 (declare (fixnum i j))
                 (let ((key (+ (max i j) (the fixnum (* nverts (min i j))))))
                   (declare (fixnum key))
                   (gethash key en-tab))))
          (declare (dynamic-extent #'add-en #'get-en))
          (do ((n (length faces)) (i 0 (+ 3 i)))
              ((>= i n))
            (declare (fixnum n i))
            (let* ((ai (aref faces (+ i 0)))
                   (bi (aref faces (+ i 1)))
                   (ci (aref faces (+ i 2)))
                   (ao (* 3 ai))
                   (bo (* 3 bi))
                   (co (* 3 ci)))
              (declare (fixnum ai bi ci ao bo co))
              (vtriangle-normal-into fns vertices vertices vertices
                                     :out-start i :start1 ao :start2 bo :start3 co)
              (let ((alpha (vtriangle-angle* vertices vertices vertices :start1 ao :start2 bo :start3 co)))
                (declare (double-float alpha))
                (incf (aref vns (+ ao 0)) (* alpha (aref fns (+ i 0))))
                (incf (aref vns (+ ao 1)) (* alpha (aref fns (+ i 1))))
                (incf (aref vns (+ ao 2)) (* alpha (aref fns (+ i 2)))))
              (let ((alpha (vtriangle-angle* vertices vertices vertices :start1 bo :start2 co :start3 ao)))
                (declare (double-float alpha))
                (incf (aref vns (+ bo 0)) (* alpha (aref fns (+ i 0))))
                (incf (aref vns (+ bo 1)) (* alpha (aref fns (+ i 1))))
                (incf (aref vns (+ bo 2)) (* alpha (aref fns (+ i 2)))))
              (let ((alpha (vtriangle-angle* vertices vertices vertices :start1 co :start2 ao :start3 bo)))
                (declare (double-float alpha))
                (incf (aref vns (+ co 0)) (* alpha (aref fns (+ i 0))))
                (incf (aref vns (+ co 1)) (* alpha (aref fns (+ i 1))))
                (incf (aref vns (+ co 2)) (* alpha (aref fns (+ i 2)))))
              (add-en ai bi i)
              (add-en bi ci i)
              (add-en ai ci i)))
          ;; Normalize vertex and edge pseudonormals
          #+(or)
          (isorfgen/vector:vdo-each (i _ vns :stride 3)
            (nvnormalize* vns :start i))
          (loop for i fixnum by 3 below (length vns) do
            (nvnormalize* vns :start i))
          ;; TODO If perf difference, put back the progressive incfs of j?
          (loop for i fixnum by 3 below (length faces) for j fixnum by 9 do
            (vnormalize-into* ens (the (simple-array double-float (3))
                                       (get-en (aref faces (+ i 0)) (aref faces (+ i 1))))
                              :out-start (+ j 0))
            (vnormalize-into* ens (the (simple-array double-float (3))
                                       (get-en (aref faces (+ i 1)) (aref faces (+ i 2))))
                              :out-start (+ j 3))
            (vnormalize-into* ens (the (simple-array double-float (3))
                                       (get-en (aref faces (+ i 0)) (aref faces (+ i 2))))
                              :out-start (+ j 6)))
          #+(or)
          (let ((j 0))
            (declare (fixnum j))
            (isorfgen/vector:vdo-each (i _ faces :stride 3)
              (isorfgen/vector:with-vcomponents ((ai bi ci) faces :start i)
                (declare (fixnum ai bi ci))
                (vnormalize-into* ens (the (simple-array double-float (3)) (get-en ai bi))
                                  :out-start j) (incf j 3)
                (vnormalize-into* ens (the (simple-array double-float (3)) (get-en bi ci))
                                  :out-start j) (incf j 3)
                (vnormalize-into* ens (the (simple-array double-float (3)) (get-en ai ci))
                                  :out-start j) (incf j 3))))
          ;; Check watertightness
          (loop for v fixnum being the hash-values in ec-tab do
            (cond ((= v 1) (error 'mesh-contains-single-edge))
                  ((> v 2) (error 'mesh-contains-triple-edge)))))
        (values spheres bvh-indices vns ens fns)))))

(declaim (ftype (function ((simple-array double-float (*))
                           (simple-array array-index (*))
                           (simple-array double-float (*))
                           (simple-array fixnum (*))
                           (simple-array double-float (3))
                           &key (:start (integer 0 0)))
                          (values (double-float 0d0)
                                  (member v0 v1 v2 e01 e02 e12 f)
                                  fixnum &optional))
                query-mesh-proximity))
(defun query-mesh-proximity (verts faces node-bvs node-ids point &key (start 0))
  "Specialized implementation of QUERY-MESH-PROXIMITY."
  (declare (optimize speed))
  (let ((cur-point (make-array 3 :element-type 'double-float))
        (best-point (make-array 3 :element-type 'double-float))
        (dist most-positive-double-float)
        (nearest-entity nil)
        (triangle-id -1))
    (declare ((simple-array double-float (*)) verts)
             ((simple-array array-index (*)) faces)
             ((simple-array double-float (*)) node-bvs)
             ((simple-array fixnum (*)) node-ids)
             ((simple-array double-float (3)) cur-point best-point)
             ((double-float 0d0) dist)
             (fixnum triangle-id)
             (dynamic-extent cur-point best-point))
    ;; This algorithm is a port of TriangleMeshDistance's
    ;; tmd::TriangleMeshDistance::_query function [1].
    ;;
    ;; [1]: https://github.com/InteractiveComputerGraphics/TriangleMeshDistance/blob/v1.0.0/TriangleMeshDistance/include/tmd/TriangleMeshDistance.h#L496-L544
    (labels ((recur (nid)
               (let ((lid (aref node-ids nid))
                     (rid (aref node-ids (1+ nid))))
                 (case lid
                   (-1 (let* ((tid rid)
                              (3*tid (* 3 tid)))
                         (declare (fixnum 3*tid))
                         (vreplace cur-point point :start2 start)
                         (multiple-value-bind (d2 nent)
                             (vsqdist-triangle cur-point verts verts verts
                                               :start2 (* 3 (aref faces (+ 3*tid 0)))
                                               :start3 (* 3 (aref faces (+ 3*tid 1)))
                                               :start4 (* 3 (aref faces (+ 3*tid 2))))
                           (when (or (eql dist most-positive-double-float)
                                     (< d2 (* dist dist)))
                             (vreplace best-point cur-point)
                             (setf dist (sqrt d2) nearest-entity nent triangle-id tid)))))
                   (t (let* ((loff (* nid +sphere-length+))
                             (roff (+ loff +sphere-length+))
                             (dl (- (vdist point node-bvs :start2 (+ loff +sphere-center-offset+))
                                    (aref node-bvs (+ loff +sphere-radius-offset+))))
                             (dr (- (vdist point node-bvs :start2 (+ roff +sphere-center-offset+))
                                    (aref node-bvs (+ roff +sphere-radius-offset+)))))
                        (declare (fixnum loff roff))
                        (cond
                          ((< dl dr)
                           (when (< dl dist) (recur lid))
                           (when (< dr dist) (recur rid)))
                          (t
                           (when (< dr dist) (recur rid))
                           (when (< dl dist) (recur lid))))))))))
      (recur 0))
    (vreplace point best-point :start1 start)
    (values dist nearest-entity triangle-id)))

;;;** Distance function

(defsection @proximity-distance-function (:title "Distance function")
  "CESOGEN/PROXIMITY can calculate the signed and unsigned distances from
a point to a triangle mesh, which allows evaluating the signed distance
function (SDF) corresponding to a triangle mesh."
  (distance-function function))

(declaim (ftype (function (mesh:triangle-mesh
                           &key (:returning (or (member :signed-distance :unsigned-distance
                                                        :closest-point :closest-cell)
                                                list)))
                          (values function &optional))
                distance-function))
(defun distance-function (mesh &key (returning :signed-distance))
  "Return a function that computes the distance from a point to MESH.
The function takes one argument, a `(SIMPLE-ARRAY DOUBLE-FLOAT (3))`
point.
RETURNING specifies the values that the function should return and their
order.
It can be one of :SIGNED-DISTANCE, :UNSIGNED-DISTANCE, :CLOSEST-POINT
and :CLOSEST-CELL, or a list of those."
  (let* ((points (mesh:points mesh))
         (cells (mesh:cells mesh))
         (returning (a:ensure-list returning))
         (want-sign (find :signed-distance returning)))
    (declare ((simple-array double-float (*)) points)
             ((simple-array array-index (*)) cells))
    (multiple-value-bind (spheres bvh-indices vns ens fns)
        (make-bvh points cells want-sign)
      (values
       (compile
        nil
        `(lambda (point)
           (declare (optimize speed)
                    #+sbcl (sb-ext:muffle-conditions sb-ext:compiler-note)
                    ((simple-array double-float (3)) point))
           (let ((q (copy-seq point)))
             ,@(if (find :closest-point returning) '() '((declare (dynamic-extent q))))
             (multiple-value-bind (dist nearest-entity tid)
                 (query-mesh-proximity ,points ,cells ,spheres ,bvh-indices q)
               ,@(if (not want-sign) '((declare (ignore nearest-entity tid)))
                     ;; This algorithm is a port of TriangleMeshDistance's
                     ;; tmd::TriangleMeshDistance::signed_distance function [1].
                     ;;
                     ;; [1]: https://github.com/InteractiveComputerGraphics/TriangleMeshDistance/blob/v1.0.0/TriangleMeshDistance/include/tmd/TriangleMeshDistance.h#L251-L290
                     `((let ((pn (make-array 3 :element-type 'double-float)))
                         (declare (dynamic-extent pn))
                         (symbol-macrolet ((3*tid (the fixnum (* 3 tid)))
                                           (9*tid (the fixnum (* 9 tid))))
                           (ecase nearest-entity
                             (v0 (vreplace pn ,vns :start2 (* 3 (aref ,cells (+ 3*tid 0)))))
                             (v1 (vreplace pn ,vns :start2 (* 3 (aref ,cells (+ 3*tid 1)))))
                             (v2 (vreplace pn ,vns :start2 (* 3 (aref ,cells (+ 3*tid 2)))))
                             (e01 (vreplace pn ,ens :start2 (+ 9*tid 0)))
                             (e12 (vreplace pn ,ens :start2 (+ 9*tid 3)))
                             (e02 (vreplace pn ,ens :start2 (+ 9*tid 6)))
                             (f (vreplace pn ,fns :start2 3*tid))))
                         (when (minusp (+ (* (- (aref point 0) (aref q 0)) (aref pn 0))
                                          (* (- (aref point 1) (aref q 1)) (aref pn 1))
                                          (* (- (aref point 2) (aref q 2)) (aref pn 2))))
                           (setf dist (- dist))))))
               (values ,@(loop for ret in returning
                               collect (ecase ret
                                         (:signed-distance 'dist)
                                         (:unsigned-distance (if want-sign '(abs dist) 'dist))
                                         (:closest-point 'q)
                                         (:closest-cell 'tid))))))))))))

;;;* Trimesh-based
;;;
;;; These need some debugging.
;;; But Trimesh is too slow to really make it worth it.
;;; Keep this because it implements trilinear interpolation which I could
;;; use to cache SDFs later if it is not too slow.

(declaim (ftype (function (pathname vector)
                          (values (simple-array double-float (*)) &optional))
                signed-distance*))
(defun signed-distance* (input points)
  "Return the signed distance from INPUT to POINTS."
  (uiop:with-temporary-file (:pathname points-file
                             :prefix "cesogen-points-" :suffix "" :type "npy")
    (uiop:with-temporary-file (:pathname values-file
                               :prefix "cesogen-values-" :suffix "" :type "npy")
      (numpy-file-format:store-array (if (eq (array-element-type points) 'double-float)
                                         points
                                         (map '(vector double-float)
                                              (lambda (p) (coerce p 'double-float))
                                              points))
                                     points-file)
      (let ((cmd (list "python" "-c"
                       (format
                        nil
                        "import numpy as np~@
                         import trimesh~@
                         np.save(~S, ~
                                 trimesh.load(~S).nearest.signed_distance(~
                                     np.load(~S).reshape(-1, 3)), ~
                                 allow_pickle=False)~%"
                        (pathname-utils:native-namestring values-file)
                        (pathname-utils:native-namestring input)
                        (pathname-utils:native-namestring points-file)))))
        (uiop:run-program cmd :error-output t))
      (numpy-file-format:load-array values-file))))

(declaim (ftype (function (pathname mesh:uniform-mesh)
                          (values function &optional))
                signed-distance-function*))
(defun signed-distance-function* (input grid)
  "Return the signed distance function of INPUT sampled on GRID."
  (declare (optimize speed))
  (let* ((origin (mesh:origin grid))
         (spacing (mesh:spacing grid))
         (dimensions (mesh:dimensions grid))
         (points (make-array (* (the fixnum
                                     (* (the fixnum
                                             (* (aref dimensions 0)
                                                (aref dimensions 1)))
                                        (aref dimensions 2)))
                                3)
                             :element-type 'double-float)))
    (declare ((simple-array double-float (3)) origin spacing)
             ((simple-array array-length (3)) dimensions))
    (let ((i 0))
      (loop with z double-float = (aref origin 2) repeat (aref dimensions 2) do
        (loop with y double-float = (aref origin 1) repeat (aref dimensions 1) do
          (loop with x double-float = (aref origin 0) repeat (aref dimensions 0) do
            (setf (aref points i) x) (incf i)
            (setf (aref points i) y) (incf i)
            (setf (aref points i) z) (incf i)
            (incf x (aref spacing 0)))
          (incf y (aref spacing 1)))
        (incf z (aref spacing 2))))
    (let ((values (signed-distance* input points)))
      (declare #+sbcl (sb-ext:muffle-conditions sb-ext:compiler-note))
      ;; Trilinear interpolation
      (lambda (point)
        (declare ((simple-array double-float (3)) point))
        ;; Using CL:FLOOR causes rounding errors leading into out of
        ;; bounds accesses. Or maybe not...?
        #+(or)
        (multiple-value-bind (c xd) (floor (aref point 0) (aref spacing 0))
          (declare (fixnum c))
          (setf c (- c (floor (/ (aref origin 0) (aref spacing 0))))
                xd (/ xd (aref spacing 0))))
        (multiple-value-bind (c xd)
            (loop for c from -1
                  for x = (aref origin 0) then (+ x (aref spacing 0))
                  while (< x (aref point 0))
                  finally (return (values c (/ (- (aref point 0)
                                                  (- x (aref spacing 0)))
                                               (aref spacing 0)))))
          (declare (fixnum c))
          (unless (< -1 c (aref dimensions 0))
            (error "out of bounds col ~A ~A" c (aref dimensions 0))) ; TODO Better message
          (multiple-value-bind (r yd)
              (loop for r from -1
                    for y = (aref origin 1) then (+ y (aref spacing 1))
                    while (< y (aref point 1))
                    finally (return (values r (/ (- (aref point 1)
                                                    (- y (aref spacing 1)))
                                                 (aref spacing 1)))))
            (declare (fixnum r))
            (unless (< -1 r (aref dimensions 1))
              (error "out of bounds row ~A ~A" r (aref dimensions 1)))
            (multiple-value-bind (s zd)
                (loop for s from -1
                      for z = (aref origin 2) then (+ z (aref spacing 2))
                      while (< z (aref point 2))
                      finally (return (values s (/ (- (aref point 2)
                                                      (- z (aref spacing 2)))
                                                   (aref spacing 2)))))
              (declare (fixnum s))
              (unless (< -1 s (aref dimensions 2))
                (error "out of bounds slice ~A ~A" s (aref dimensions 2)))
              (let* ((nc (aref dimensions 0))
                     (nr (aref dimensions 1))
                     (i0 (+ c (the fixnum (* nc (+ r (the fixnum (* nr s)))))))
                     (i4 (+ i0 (the fixnum (* nc nr))))
                     (f0 (aref values i0))
                     (f1 (aref values (+ i0 1)))
                     (f2 (aref values (+ i0 nc)))
                     (f3 (aref values (+ i0 1 nc)))
                     (f4 (aref values i4))
                     (f5 (aref values (+ i4 1)))
                     (f6 (aref values (+ i4 nc)))
                     (f7 (aref values (+ i4 1 nc))))
                (declare (fixnum i0 i4))
                (+ (* (- 1 zd)
                      (+ (* (- 1 yd)
                            (+ (* (- 1 xd) f0) (* xd f1)))
                         (* yd
                            (+ (* (- 1 xd) f2) (* xd f3)))))
                   (* zd
                      (+ (* (- 1 yd)
                            (+ (* (- 1 xd) f4) (* xd f5)))
                         (* yd
                            (+ (* (- 1 xd) f6) (* xd f7))))))))))))))

;;; rtree is bindings around libspatialindex, which has c api.
;;; could literally use it for cesogen.
;;; that's what trimesh uses.

;;; could cache the sdfs, with like --just-sdf.
;;; write to the npy file, so that it's faster to reread.
;;; just need to have an associated grid.
;;; would have to see the performance, because right now trimesh is too
;;; slow to calculate the initial grid.

;;; note: openvdb also has good computational geometry primitives.

;;; FIXME When mentioning the sources of code and ideas/inspiration, can
;;; write: based on ideas presented in...
;;; (and code which is mechanically the same due to the algorithm).


;;; Eventually could try different BVHs and replace the code from TMD.


;;; HERE DOING THIS.
;;;
;;; sphere-x symbol macro
;;; rename to node idx
;;; or some other than indices?
;;; nids ?
;;;
;;; called child nodes.
;;; what can I call them better?
;;;
;;; for aabb can follow this: https://jacco.ompf2.com/2022/04/13/how-to-build-a-bvh-part-1-basics/
;;; it is UNLICENSE.
;;; so I could follow closely and replace the code. but that adds up to the same...
;;; if I want to implement myself, would need to follow a book or something...
;;;
;;; actually that article has a few tips for optimization


;;; It's running correctly, all isorfgen/vector stuff removed, just left with stl:read-mesh.
;;; optimization is good, I think.
;;; Oh TODO Maybe test with inline functions rather than macros.
;;; And the random extra removals needed.
;;; Could do that over the weekend, etc.
