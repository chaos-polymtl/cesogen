;;;; mesh.lisp — Mesh classes
;;;;
;;;; SPDX-FileCopyrightText: Copyright (c) 2022-2024 Paul A. Patience <paul@apatience.com>
;;;; SPDX-License-Identifier: MIT

;;;* Package definition

(uiop:define-package #:cesogen/mesh
  (:documentation "Mesh classes.
See @CESOGEN-MESH.")
  (:use #:common-lisp)
  (:import-from #:alexandria #:array-length)
  (:import-from #:mgl-pax #:defsection #:section #:reader))
(in-package #:cesogen/mesh)

;;;* Documentation

(defsection @cesogen-mesh (:title "Mesh classes")
  (@mesh-operations section)
  (@mesh-uniform section)
  (@mesh-triangle section))

;;;* Implementation
;;;** Helpers

(deftype array-index ()
  '(unsigned-byte 32))

;;;** General operations

(defsection @mesh-operations (:title "General operations")
  (points generic-function)
  (cells generic-function)
  (point-data generic-function)
  (cell-data generic-function)
  (bounds generic-function)
  (volume generic-function)
  (point-distances generic-function)
  (cell-distances generic-function))

(defgeneric points (mesh)
  (:documentation "Return the points of MESH."))

(defgeneric cells (mesh)
  (:documentation "Return the cells of MESH."))

(defgeneric point-data (mesh)
  (:documentation "Return the point data of MESH."))

(defgeneric cell-data (mesh)
  (:documentation "Return the cell data of MESH."))

(defgeneric bounds (mesh)
  (:documentation "Return the bounds of MESH."))

(defgeneric volume (mesh)
  (:documentation "Return the volume of MESH."))

(defgeneric point-distances (mesh object)
  (:documentation "Return the distances from the points of MESH to reference OBJECT.
This is the ℓ² error of the points of MESH with respect to OBJECT."))

(defgeneric cell-distances (mesh object)
  (:documentation "Return the distances from the cell centers of MESH to reference OBJECT.
This is the ℓ² error of the cells of MESH with respect to OBJECT."))

;;;** Uniform meshes

(defsection @mesh-uniform (:title "Uniform meshes")
  (origin generic-function)
  (spacing generic-function)
  (dimensions generic-function)
  (uniform-mesh class)
  (origin (reader uniform-mesh))
  (spacing (reader uniform-mesh))
  (dimensions (reader uniform-mesh))
  (print-object (method () (uniform-mesh t)))
  (make-uniform-mesh function)
  (bounds (method () (uniform-mesh))))

(defgeneric origin (mesh)
  (:documentation "Return the origin of the uniform mesh."))

(defgeneric spacing (mesh)
  (:documentation "Return the spacing of the uniform mesh."))

(defgeneric dimensions (mesh)
  (:documentation "Return the dimensions of the uniform mesh."))

(defclass uniform-mesh ()
  ((%origin
    :initarg :origin
    :reader origin
    :type (simple-array double-float (3))
    :documentation "Origin of the uniform mesh.")
   (%spacing
    :initarg :spacing
    :reader spacing
    :type (simple-array double-float (3))
    :documentation "Spacing of the uniform mesh.")
   (%dimensions
    :initarg :dimensions
    :reader dimensions
    :type (simple-array array-length (3))
    :documentation "Dimensions of the uniform mesh."))
  (:default-initargs
   :origin (error "ORIGIN is required.")
   :spacing (error "SPACING is required.")
   :dimensions (error "DIMENSIONS is required."))
  (:documentation "Uniform mesh.
Uniform meshes are represented by origin, spacing and dimension vectors.
The topology and point coordinates are implicit."))

(defmethod print-object ((mesh uniform-mesh) stream)
  "Print MESH to STREAM with its origin, spacing and dimensions."
  (print-unreadable-object (mesh stream :type t)
    (format stream "~@<~S ~S ~S~:@>" (origin mesh) (spacing mesh) (dimensions mesh))))

(defun make-uniform-mesh (bounds &key spacing dimensions)
  "Make a uniform mesh with some of BOUNDS, SPACING and DIMENSIONS.
At least one of SPACING and DIMENSIONS must be provided.
If both are provided, BOUNDS is interpreted as the origin."
  (flet ((check-length (name sequence want-length)
           (let ((extra (- (length sequence) want-length)))
             (cond
               ((minusp extra)
                (error (format nil "~~@<~@(~A~) ~~S is missing ~~A element~~:P.~~:@>"
                               name)
                       (type-of bounds) (- extra)))
               ((plusp extra)
                (error (format nil "~~@<~@(~A~) ~~S contains ~~A trailing element~~:P.~~:@>"
                               name)
                       (type-of bounds) extra)))))
         (reals (sequence)
           (map '(vector double-float) (lambda (el) (float el 1d0)) sequence))
         (lengths (sequence)
           (coerce sequence '(vector array-length))))
    (declare (dynamic-extent #'check-length)
             (inline reals lengths))
    (cond
      ((not (or (null spacing) (null dimensions)))
       (check-length "origin" bounds 3)
       (check-length "spacing" spacing 3)
       (check-length "dimensions" dimensions 3)
       (make-instance 'uniform-mesh
                      :origin (reals bounds)
                      :spacing (reals spacing)
                      :dimensions (lengths dimensions)))
      ((not (null spacing))
       (check-length "bounds" bounds 6)
       (check-length "spacing" spacing 3)
       (let ((lower (reals (subseq bounds 0 3)))
             (upper (reals (subseq bounds 3)))
             (spacing (reals spacing)))
         (make-instance 'uniform-mesh
                        :origin lower
                        :spacing spacing
                        :dimensions (map '(vector array-length)
                                         (lambda (l s u) (1+ (floor (- u l) s)))
                                         lower spacing upper))))
      ((not (null dimensions))
       (check-length "bounds" bounds 6)
       (check-length "dimensions" dimensions 3)
       (let ((lower (reals (subseq bounds 0 3)))
             (upper (reals (subseq bounds 3)))
             (dimensions (lengths dimensions)))
         (make-instance 'uniform-mesh
                        :origin lower
                        :spacing (map '(vector double-float)
                                      (lambda (l u d) (/ (- u l) (1- d)))
                                      lower upper dimensions)
                        :dimensions dimensions)))
      (t (error "SPACING or DIMENSIONS is required.")))))

(defmethod bounds ((mesh uniform-mesh))
  "Compute the bounds of MESH."
  (declare (optimize speed))
  (flet ((upper (l s d) (+ l (* s (1- d)))))
    (declare (inline upper))
    (let ((origin (origin mesh))
          (spacing (spacing mesh))
          (dimensions (dimensions mesh))
          (bounds (make-array 6 :element-type 'double-float)))
      (declare ((simple-array double-float (3)) origin spacing)
               ((simple-array array-length (3)) dimensions))
      (setf (aref bounds 0) (aref origin 0)
            (aref bounds 1) (aref origin 1)
            (aref bounds 2) (aref origin 2)
            (aref bounds 3) (upper (aref origin 0) (aref spacing 0) (aref dimensions 0))
            (aref bounds 4) (upper (aref origin 1) (aref spacing 1) (aref dimensions 1))
            (aref bounds 5) (upper (aref origin 2) (aref spacing 2) (aref dimensions 2)))
      bounds)))

;;;** Unstructured meshes

(defsection @mesh-unstructured (:title "Unstructured meshes")
  (unstructured-mesh class)
  (points (reader unstructured-mesh))
  (cells (reader unstructured-mesh))
  (point-data (reader unstructured-mesh))
  (cell-data (reader unstructured-mesh))
  (print-object (method () (unstructured-mesh t))))

(defclass unstructured-mesh ()
  ((%points
    :initarg :points
    :reader points
    :type (simple-array double-float (*))
    :documentation "Points of the mesh.")
   (%cells
    :initarg :cells
    :reader cells
    :type (simple-array array-index (*))
    :documentation "Cells of the mesh.")
   (%point-data
    :initarg :point-data
    :reader point-data
    :type hash-table
    :documentation "Point data of the mesh.")
   (%cell-data
    :initarg :cell-data
    :reader cell-data
    :type hash-table
    :documentation "Cell data of the mesh."))
  (:default-initargs
   :points (error "POINTS is required.")
   :cells (error "CELLS is required.")
   :point-data (make-hash-table :test 'equal)
   :cell-data (make-hash-table :test 'equal))
  (:documentation "Abstract class for all unstructured meshes.
Unstructured meshes are stored as points and cells, i.e., triangles,
tetrahedra, etc.
The points are stored in a flat vector of consecutive coordinates, e.g.,
`#(x1 y1 z1 x2 y2 z2 …)`, and the cells are stored in a flat vector of
consecutive point indices (not offsets into the points vector)."))

(defmethod print-object ((mesh unstructured-mesh) stream)
  "Print MESH to STREAM with its point and cell count.
Also print the count of point data and cell data if nonzero."
  (print-unreadable-object (mesh stream :type t)
    (format stream "~@<points ~A cells ~A~@[ point-data ~A~]~@[ cell-data ~A~]~:@>"
            (floor (length (points mesh)) 3)
            (floor (length (cells mesh))
                   ;; TODO: Move this to some appropriately named generic function.
                   (etypecase mesh
                     (triangle-mesh 3)
                     (tetrahedral-mesh 4)))
            (let ((n (hash-table-count (point-data mesh))))
              (if (plusp n) n nil))
            (let ((n (hash-table-count (cell-data mesh))))
              (if (plusp n) n nil))))
  mesh)

;;; Make a generic MAKE-MESH?

;;; A hypothetical clean operation would drop unused points, so do not
;;; bother here.
(defun make-homogeneous-mesh (result-type points cells point-data cell-data)
  "Make a homogeneous mesh from POINTS and CELLS.
If CELLS is NIL, indexate the unindexed homogeneous mesh stored in
POINTS."
  (symbol-macrolet ((point-length 3))
    (let ((cell-length (ecase result-type
                         (triangle-mesh 3)
                         (tetrahedral-mesh 4))))
      (cond
        ((null cells)
         (let ((num-coords (length points)))
           (unless (zerop (mod num-coords point-length))
             (error "~@<Unindexed cells ~S contains ~A trailing coordinate~:P.~:@>"
                    (type-of points) (mod num-coords point-length)))
           (let ((num-indices (floor num-coords point-length)))
             (unless (zerop (mod num-indices cell-length))
               (error "~@<Unindexed cells ~S contains ~A trailing ind~:*~[ices~;ex~:;ices~].~:@>"
                      (type-of points) (mod num-indices cell-length)))
             (let ((points-table (make-hash-table :test 'equalp))
                   (cells (make-array num-indices :element-type 'array-index)))
               (loop for i below num-indices for j by point-length do
                 (let ((p (map '(vector double-float)
                               (lambda (x) (coerce x 'double-float))
                               (subseq points j (+ j point-length)))))
                   (setf (aref cells i) (or (gethash p points-table)
                                            (setf (gethash p points-table)
                                                  (hash-table-count points-table))))))
               (let ((points (make-array (* point-length (hash-table-count points-table))
                                         :element-type 'double-float)))
                 (loop for p being the hash-keys of points-table using (hash-value i) do
                   (replace points p :start1 (* point-length i)))
                 (make-instance result-type :points points :cells cells
                                            :point-data point-data :cell-data cell-data))))))
        (t
         (multiple-value-bind (num-points extra-coords) (floor (length points) point-length)
           (unless (zerop extra-coords)
             (error "~@<Points ~S contains ~A trailing coordinate~:P.~:@>"
                    (type-of points) extra-coords))
           (let ((num-indices (length cells)))
             (unless (zerop (mod num-indices cell-length))
               (error "~@<Cells ~S contains ~A trailing ind~:*~[ices~;ex~:;ices~].~:@>"
                      (type-of cells) (mod num-indices cell-length)))
             (loop for i below num-indices do
               (when (>= (aref cells i) num-points)
                 (error 'type-error :datum (aref cells i)
                                    :expected-type `(integer 0 (,num-points)))))
             (make-instance
              result-type
              :points (if (eq (array-element-type points) 'double-float)
                          (copy-seq points)
                          (map '(vector double-float)
                               (lambda (p) (coerce p 'double-float))
                               points))
              :cells (coerce cells '(vector array-index))
              :point-data point-data :cell-data cell-data))))))))

;;;** Triangle meshes

(defsection @mesh-triangle (:title "Triangle meshes")
  (triangle-mesh class)
  (make-triangle-mesh function)
  (bounds (method () (triangle-mesh)))
  (point-distances (method () (triangle-mesh function)))
  (cell-distances (method () (triangle-mesh function))))

(defclass triangle-mesh (unstructured-mesh) ()
  (:documentation "Triangle mesh."))

(defun make-triangle-mesh (points cells &key (point-data (make-hash-table :test 'equal))
                                          (cell-data (make-hash-table :test 'equal)))
  "Make a triangle mesh from POINTS and CELLS.
If CELLS is NIL, indexate the unindexed triangle mesh stored in POINTS."
  (make-homogeneous-mesh 'triangle-mesh points cells point-data cell-data))

(defmethod bounds ((mesh triangle-mesh))
  "Compute the bounds of MESH."
  (declare (optimize speed))
  (let ((points (points mesh))
        (cells (cells mesh))
        (bounds (make-array 6 :element-type 'double-float
                              :initial-contents (list most-positive-double-float
                                                      most-positive-double-float
                                                      most-positive-double-float
                                                      most-negative-double-float
                                                      most-negative-double-float
                                                      most-negative-double-float))))
    (declare ((simple-array double-float (*)) points)
             ((simple-array array-index (*)) cells))
    (loop for i fixnum by 3 below (length cells) do
      (let* ((j (* 3 (aref cells (+ i 0))))
             (x1 (aref points (+ j 0)))
             (y1 (aref points (+ j 1)))
             (z1 (aref points (+ j 2)))
             (j (* 3 (aref cells (+ i 1))))
             (x2 (aref points (+ j 0)))
             (y2 (aref points (+ j 1)))
             (z2 (aref points (+ j 2)))
             (j (* 3 (aref cells (+ i 2))))
             (x3 (aref points (+ j 0)))
             (y3 (aref points (+ j 1)))
             (z3 (aref points (+ j 2))))
        (alexandria:minf (aref bounds 0) x1 x2 x3)
        (alexandria:minf (aref bounds 1) y1 y2 y3)
        (alexandria:minf (aref bounds 2) z1 z2 z3)
        (alexandria:maxf (aref bounds 3) x1 x2 x3)
        (alexandria:maxf (aref bounds 4) y1 y2 y3)
        (alexandria:maxf (aref bounds 5) z1 z2 z3)))
    bounds))

;;; Algorithm described in “Efficient feature extraction for 2D/3D
;;; objects in mesh representation” by Cha Zhang and Tsuhan Chen (2001) [1,2].
;;;
;;; [1]: https://doi.org/10.1109/ICIP.2001.958278
;;; [2]: http://chenlab.ece.cornell.edu/Publication/Cha/icip01_Cha.pdf (preprint, presumably)
(defmethod volume ((mesh triangle-mesh))
  "Compute the volume of MESH."
  (declare (optimize speed))
  (loop with points of-type (simple-array double-float (*)) = (points mesh)
        with cells of-type (simple-array array-index (*)) = (cells mesh)
        for ci below (length cells) by 3
        for p1 = (* 3 (aref cells (+ 0 ci)))
        for p2 = (* 3 (aref cells (+ 1 ci)))
        for p3 = (* 3 (aref cells (+ 2 ci)))
        for x1 = (aref points (+ 0 p1))
        for y1 = (aref points (+ 1 p1))
        for z1 = (aref points (+ 2 p1))
        for x2 = (aref points (+ 0 p2))
        for y2 = (aref points (+ 1 p2))
        for z2 = (aref points (+ 2 p2))
        for x3 = (aref points (+ 0 p3))
        for y3 = (aref points (+ 1 p3))
        for z3 = (aref points (+ 2 p3))
        sum (+ (- (* x3 y2 z1))
               (+ (* x2 y3 z1))
               (+ (* x3 y1 z2))
               (- (* x1 y3 z2))
               (- (* x2 y1 z3))
               (+ (* x1 y2 z3)))
          into result double-float
        finally (return (/ result 6d0))))

;;; POINT-DISTANCES could also be specialized to a TRIANGLE-MESH object,
;;; which would be converted with CESOGEN/PROXIMITY:DISTANCE-FUNCTION,
;;; but that would result in a circular dependency between CESOGEN/MESH
;;; and CESOGEN/PROXIMITY.
;;; The specialization will have to go into another package.
(defmethod point-distances ((mesh triangle-mesh) (object function))
  "Return the distances from the points of MESH to reference OBJECT.
The distances are unsigned.
OBJECT must take one `(SIMPLE-ARRAY DOUBLE-FLOAT (3))` point argument
and return its possibly signed distance to it as a DOUBLE-FLOAT."
  (declare (optimize speed))
  (let* ((points (points mesh))
         (distances (make-array (floor (length points) 3) :element-type 'double-float))
         (p (make-array 3 :element-type 'double-float)))
    (declare ((simple-array double-float (*)) points)
             (dynamic-extent p))
    (loop for k fixnum below (length distances)
          for i fixnum by 3
          do (replace p points :start2 i)
             (setf (aref distances k) (abs (the double-float (funcall object p)))))
    distances))

(defmethod cell-distances ((mesh triangle-mesh) (object function))
  "Return the distances from the cell centers of MESH to reference OBJECT.
The distances are unsigned.
OBJECT must take one `(SIMPLE-ARRAY DOUBLE-FLOAT (3))` point argument
and return its possibly signed distance to it as a DOUBLE-FLOAT."
  (declare (optimize speed))
  (let* ((points (points mesh))
         (cells (cells mesh))
         (distances (make-array (floor (length cells) 3) :element-type 'double-float))
         (center (make-array 3 :element-type 'double-float)))
    (declare ((simple-array double-float (*)) points)
             ((simple-array array-index (*)) cells)
             (dynamic-extent center))
    (loop for k fixnum below (length distances)
          with j fixnum = 0
          for i1 fixnum = (prog1 (* 3 (aref cells j)) (incf j))
          for i2 fixnum = (prog1 (* 3 (aref cells j)) (incf j))
          for i3 fixnum = (prog1 (* 3 (aref cells j)) (incf j))
          do (setf (aref center 0) (* 1/3 (+ (aref points (+ i1 0))
                                             (aref points (+ i2 0))
                                             (aref points (+ i3 0))))
                   (aref center 1) (* 1/3 (+ (aref points (+ i1 1))
                                             (aref points (+ i2 1))
                                             (aref points (+ i3 1))))
                   (aref center 2) (* 1/3 (+ (aref points (+ i1 2))
                                             (aref points (+ i2 2))
                                             (aref points (+ i3 2))))
                   (aref distances k) (abs (the double-float (funcall object center)))))
    distances))

;;;** Tetrahedral meshes

(defsection @mesh-tetrahedral (:title "Tetrahedral meshes")
  (tetrahedral-mesh class)
  (make-tetrahedral-mesh function))

(defclass tetrahedral-mesh (unstructured-mesh) ()
  (:documentation "Tetrahedral mesh."))

(defun make-tetrahedral-mesh (points cells &key (point-data (make-hash-table :test 'equal))
                                             (cell-data (make-hash-table :test 'equal)))
  "Make a tetrahedral mesh from POINTS and CELLS.
If CELLS is NIL, indexate the unindexed tetrahedral mesh stored in
POINTS."
  (make-homogeneous-mesh 'tetrahedral-mesh points cells point-data cell-data))
