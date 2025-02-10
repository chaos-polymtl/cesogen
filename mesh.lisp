;;;; mesh.lisp — Mesh classes
;;;;
;;;; SPDX-FileCopyrightText: Copyright (c) 2022-2025 Paul A. Patience <paul@apatience.com>
;;;; SPDX-License-Identifier: MIT

;;;* Package definition

(uiop:define-package #:cesogen/mesh
  (:documentation "Mesh classes.
See @CESOGEN-MESH.")
  (:use #:common-lisp)
  (:local-nicknames (#:a #:alexandria))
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

(defmacro with-known-inefficiencies (&body body)
  `(locally (declare #+sbcl (sb-ext:muffle-conditions sb-ext:compiler-note))
     ,@body))

;;;** General operations

(defsection @mesh-operations (:title "General operations")
  (points generic-function)
  (cells generic-function)
  (point-data generic-function)
  (cell-data generic-function)
  (points-per-cell generic-function)
  (bounds generic-function)
  (area generic-function)
  (volume generic-function)
  (point-neighbors generic-function)
  (cell-neighbors generic-function)
  (clean generic-function)
  (extract generic-function)
  (separate generic-function)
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

;;; TODO: Probably have N-POINTS specialized on a keyword of the cell
;;; kind, and have CELL-KIND or CELL-KINDS specialized on meshes.
;;;
;;; This name is better than CELL-LENGTH, because it extends to
;;; EDGES-PER-CELL and FACES-PER-CELL.
(defgeneric points-per-cell (mesh)
  (:documentation "Return the number of points in a cell of MESH."))

(defgeneric point-neighbors (mesh)
  (:documentation "Compute the point adjacency list of MESH."))

(defgeneric cell-neighbors (mesh &key &allow-other-keys)
  (:documentation "Compute the cell adjacency list of MESH."))

(defgeneric bounds (mesh)
  (:documentation "Return the bounds of MESH."))

(defgeneric area (mesh)
  (:documentation "Return the area of MESH."))

(defgeneric volume (mesh)
  (:documentation "Return the volume of MESH."))

(defgeneric clean (mesh)
  (:documentation "Remove duplicate points and unused points in MESH."))

(defgeneric extract (mesh &key &allow-other-keys)
  (:documentation "Return a subset of MESH."))

(defgeneric separate (mesh &key &allow-other-keys)
  (:documentation "Return a list of the disjoint meshes in MESH."))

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
    :type (simple-array a:array-length (3))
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
           (coerce sequence '(vector a:array-length))))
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
                        :dimensions (map '(vector a:array-length)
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
               ((simple-array a:array-length (3)) dimensions))
      (setf (aref bounds 0) (aref origin 0)
            (aref bounds 1) (aref origin 1)
            (aref bounds 2) (aref origin 2)
            (aref bounds 3) (upper (aref origin 0) (aref spacing 0) (aref dimensions 0))
            (aref bounds 4) (upper (aref origin 1) (aref spacing 1) (aref dimensions 1))
            (aref bounds 5) (upper (aref origin 2) (aref spacing 2) (aref dimensions 2)))
      bounds)))

(defmethod area ((mesh uniform-mesh))
  "Compute the area of MESH."
  (declare (optimize speed))
  (let* ((bounds (bounds mesh))
         (dx (- (aref bounds 3) (aref bounds 0)))
         (dy (- (aref bounds 4) (aref bounds 1)))
         (dz (- (aref bounds 5) (aref bounds 2))))
    (declare ((simple-array double-float (6)) bounds))
    (+ (* 2 dy dz) (* 2 dx dz) (* 2 dx dy))))

(defmethod volume ((mesh uniform-mesh))
  "Compute the volume of MESH."
  (declare (optimize speed))
  (let* ((bounds (bounds mesh))
         (dx (- (aref bounds 3) (aref bounds 0)))
         (dy (- (aref bounds 4) (aref bounds 1)))
         (dz (- (aref bounds 5) (aref bounds 2))))
    (declare ((simple-array double-float (6)) bounds))
    (* dx dy dz)))

;;;** Unstructured meshes

(defsection @mesh-unstructured (:title "Unstructured meshes")
  (unstructured-mesh class)
  (points (reader unstructured-mesh))
  (cells (reader unstructured-mesh))
  (point-data (reader unstructured-mesh))
  (cell-data (reader unstructured-mesh))
  (print-object (method () (unstructured-mesh t)))
  (point-neighbors (method () (unstructured-mesh)))
  (cell-neighbors (method () (unstructured-mesh)))
  (clean (method () (unstructured-mesh)))
  (separate (method () (unstructured-mesh))))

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
            (floor (length (cells mesh)) (points-per-cell mesh))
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
    (let ((cell-length (points-per-cell result-type)))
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

;;; The neighbors are stored in two vectors, one for IDs and one for
;;; offsets.
;;; The offsets vector is conceptually the same as the one used in
;;; unstructured meshes in VTK and Axom Mint, and which Cesogen will
;;; eventually use in its own mixed meshes.

;;; TODO: Maybe return an instance of a dedicated neighbors class rather
;;; than a cons.
;;; Perhaps when CELL-NEIGHBORS is extended to non-manifold and mixed
;;; meshes, at which time it too will need the offsets vector.
;;;
;;; Building the flat adjacency list directly is much slower than
;;; building the nested adjacency list and flattening it afterwards.
(defmethod point-neighbors ((mesh unstructured-mesh))
  (declare (optimize speed))
  (let* ((cells (cells mesh))
         (cell-length (points-per-cell mesh))
         (n-points (floor (length (the (simple-array double-float (*)) (points mesh)))
                          3))
         (nested-neighbors         ; neighbors made up of nested vectors
           (loop with result = (make-array n-points :initial-element nil)
                 for i below n-points
                 do (setf (aref result i) (make-array 0 :element-type 'array-index
                                                        :adjustable t :fill-pointer t))
                 finally (return result))))
    (declare ((simple-array array-index (*)) cells)
             (fixnum cell-length))
    ;; Fill NESTED-NEIGHBORS
    (flet ((push-neighbor (p1 p2)
             (let ((v (aref nested-neighbors p1)))
               (declare ((vector array-index) v))
               (unless (find p2 v)
                 (vector-push-extend p2 v)))))
      (declare (inline push-neighbor))
      (loop for coff below (length cells) by cell-length
            do (loop for i below cell-length
                     for p1 = (aref cells (+ coff i)) then p2
                     for p2 = (aref cells (+ coff (mod (1+ i) cell-length)))
                     do (push-neighbor p1 p2)
                        (push-neighbor p2 p1))))
    ;; Flatten NESTED-NEIGHBORS
    (loop with neighbors = (make-array (loop for v of-type (vector array-index)
                                               across nested-neighbors
                                             sum (length v) of-type a:array-length)
                                       :element-type 'array-index)
          with offsets = (make-array (1+ n-points) :element-type 'a:array-length)
          for pid below n-points
          for noff of-type a:array-length = 0 then (+ noff (length v))
          for v of-type (vector array-index) across nested-neighbors
          do (with-known-inefficiencies
               (replace neighbors v :start1 noff))
             (setf (aref offsets pid) noff)
          finally (setf (aref offsets n-points) (length neighbors))
                  (return (cons neighbors offsets)))))

;;; Currently requires a manifold mesh because it does not return an
;;; offsets vector.
(defmethod cell-neighbors ((mesh unstructured-mesh) &key (connected-by :edge))
  (declare (optimize speed))
  #.(assert (a:type= 'array-index '(unsigned-byte 32)))
  (ecase connected-by
    (:point (error "Computing point-connected cell neighbors is currently unsupported."))
    (:edge)
    (:face (error "Computing face-connected cell neighbors is currently unsupported.")))
  (let* ((cells (cells mesh))
         (cell-length (points-per-cell mesh))
         (n-cell-indices (length cells))
         (n-cells (floor n-cell-indices cell-length))
         (edge-cells (make-hash-table :test 'eql)))
    (declare ((simple-array array-index (*)) cells)
             (fixnum cell-length))
    (flet ((edge-id (p1 p2)
             (with-known-inefficiencies
               (+ p1 (ash p2 32)))))
      (declare (inline edge-id))
      ;; Fill EDGE-CELLS
      (loop for cid below n-cells
            for coff below n-cell-indices by cell-length
            do (loop for i below cell-length
                     for p1 = (aref cells (+ coff i)) then p2
                     for p2 = (aref cells (+ coff (mod (1+ i) cell-length)))
                     do (setf (gethash (edge-id p1 p2) edge-cells) cid)))
      ;; Convert EDGE-CELLS
      (loop with neighbors = (make-array n-cell-indices :element-type 'array-index)
            for coff below n-cell-indices by cell-length
            do (loop for i below cell-length
                     for p1 = (aref cells (+ coff i)) then p2
                     for p2 = (aref cells (+ coff (mod (1+ i) cell-length)))
                     for cid = (gethash (edge-id p2 p1) edge-cells)
                     when (null cid)
                       do (error "Half-edge (~A,~A) does not exist." p2 p1)
                     do (setf (aref neighbors (+ coff i)) cid))
            finally (return neighbors)))))

(defmethod clean ((mesh unstructured-mesh))
  "Remove duplicate points and unused points in MESH."
  (declare (optimize speed))
  (loop with points of-type (simple-array double-float (*)) = (points mesh)
        with cells of-type (simple-array array-index (*)) = (cells mesh)
        with points-table = (make-hash-table :test 'equalp)
        with new-cells = (make-array (length cells) :element-type 'array-index)
        for coff below (length cells)
        for poff = (* 3 (aref cells coff))
        for pvec = (subseq points poff (+ 3 poff))
        for pid = (gethash pvec points-table)
        when (null pid)
          do (setf pid (hash-table-count points-table)
                   (gethash pvec points-table) pid)
        do (setf (aref new-cells coff) pid)
        finally (return
                  (loop with new-points = (make-array (* 3 (hash-table-count points-table))
                                                      :element-type 'double-float)
                        for pvec of-type (simple-array double-float (3))
                          being the hash-keys of points-table using (hash-value pid)
                        for poff = (* 3 (the array-index pid))
                        do (replace new-points pvec :start1 poff)
                        finally (return (make-instance (type-of mesh)
                                                       :points new-points
                                                       :cells new-cells))))))

;;; POINTS and CELLS can be either vectors of IDs to extract or
;;; predicates taking an ID parameter.
;;;
;;; Possible other names: SUBSET, SUBMESH.
;;;
;;; TODO: Relax requirement on vector element-type of KEEP-POINTS and
;;; KEEP-CELLS?
(defmethod extract ((mesh unstructured-mesh) &key ((:points keep-points) nil keep-points-p)
                                               ((:cells keep-cells)))
  (declare (optimize speed)
           (ignore keep-points))
  (unless (null keep-points-p)
    (error "Extracting POINTS is currently unsupported."))
  (let ((cells (cells mesh))
        (cell-length (points-per-cell mesh))
        (new-cells (make-array 0 :element-type 'array-index
                                 :adjustable t :fill-pointer t)))
    (declare ((simple-array array-index (*)) cells)
             (fixnum cell-length))
    (flet ((push-cell (cid)
             (declare (array-index cid))
             (loop for coff of-type a:array-index from (* cid cell-length)
                   repeat cell-length
                   do (vector-push-extend (aref cells coff) new-cells))))
      (declare (inline push-cell))
      (etypecase keep-cells
        (vector
         (locally (declare ((simple-array array-index (*)) keep-cells))
           (loop for cid across keep-cells
                 do (push-cell cid))))
        (function
         (loop for cid below (floor (length cells) cell-length)
               when (funcall keep-cells cid)
                 do (push-cell cid)))))
    (clean (make-instance (type-of mesh)
                          :points (points mesh)
                          ;; Wasteful copy, oh well.
                          :cells (copy-seq new-cells)))))

;;; TODO: Return a list or a vector?
(defmethod separate ((mesh unstructured-mesh)
                     &key (point-neighbors nil point-neighbors-p)
                       (cell-neighbors nil cell-neighbors-p))
  "Return a list of the disjoint meshes in MESH.
Whichever of POINT-NEIGHBORS and CELL-NEIGHBORS is provided is used as
the adjacency list.
If either is T, compute the requested adjacency list via the same-named
methods.
If neither is provided, the point adjacency list is computed."
  (declare (optimize speed))
  (cond
    ((and point-neighbors-p cell-neighbors-p)
     (error "Cannot supply both POINT-NEIGHBORS and CELL-NEIGHBORS."))
    (cell-neighbors-p
     ;; Unlike the point-connected version, this queue's size is fixed
     ;; for now, which is faster, because the mesh is supposed to be
     ;; manifold.
     ;; The queue could be shortened and turned into a ring buffer,
     ;; because the maximum number of nodes in a ternary tree of height h
     ;; is (/ (1- (expt 3 (1+ h))) 2), so the height of a balanced
     ;; ternary tree of n nodes is (ceiling (1- (log (1+ (* 2 n)) 3)))
     ;; and the maximum number of leaves given height h is (expt 3 h).
     ;; However, the repeated modulo operations would probably make it
     ;; slower.
     (let* ((cell-length (points-per-cell mesh))
            (n-cells (floor (length (the (simple-array array-index (*)) (cells mesh)))
                            cell-length))
            (components (make-array n-cells :element-type 'fixnum :initial-element -1))
            (n-components 0)
            (%queue (make-array n-cells :element-type 'array-index))
            (%queue-start 0)
            (%queue-end 0))
       (declare (fixnum cell-length)
                (a:array-length n-components %queue-start %queue-end))
       (labels ((clear-queue () (setf %queue-start 0 %queue-end 0))
                (enqueue (value)
                  (setf (aref %queue %queue-end) value)
                  (prog1 %queue-end
                    (incf %queue-end)))
                (dequeue ()
                  (if (< %queue-start %queue-end)
                      (prog1 (aref %queue %queue-start)
                        (incf %queue-start))
                      nil))
                (maybe-enqueue (cid)
                  (cond ((minusp (aref components cid))
                         (setf (aref components cid) n-components)
                         (enqueue cid))
                        (t nil))))
         (declare (inline clear-queue enqueue dequeue maybe-enqueue))
         ;; Breadth-first search
         (loop with neighbors of-type (simple-array array-index (*))
                 = (if (eq cell-neighbors t) (cell-neighbors mesh) cell-neighbors)
               for cid below n-cells
               unless (null (maybe-enqueue cid))
                 do (loop for cid = (dequeue)
                          until (null cid)
                          do (loop for coff of-type a:array-index from (* cid cell-length)
                                   repeat cell-length
                                   do (maybe-enqueue (aref neighbors coff))))
                    (incf n-components)
                    (clear-queue))
         ;; Separate
         (loop for component of-type a:array-length below n-components
               collect (extract mesh :cells (lambda (cid)
                                              (declare (array-index cid))
                                              (eql component (aref components cid))))))))
    (t
     (let* ((n-points (floor (length (the (simple-array double-float (*)) (points mesh)))
                             3))
            (cells (cells mesh))
            (components (make-array n-points :element-type 'fixnum :initial-element -1))
            (n-components 0)
            (%queue (make-array 0 :element-type 'array-index :adjustable t :fill-pointer t))
            (%queue-start 0))
       (declare ((simple-array array-index (*)) cells)
                (a:array-length n-components %queue-start))
       (labels ((clear-queue () (setf %queue-start 0 (fill-pointer %queue) 0))
                (enqueue (value) (vector-push-extend value %queue))
                (dequeue ()
                  (if (< %queue-start (length %queue))
                      (prog1 (aref %queue %queue-start)
                        (incf %queue-start))
                      nil))
                (maybe-enqueue (pid)
                  (cond ((minusp (aref components pid))
                         (setf (aref components pid) n-components)
                         (enqueue pid))
                        (t nil))))
         (declare (inline clear-queue enqueue dequeue maybe-enqueue))
         ;; Breadth-first search
         (destructuring-bind (neighbors . offsets)
             (if (or (not point-neighbors-p) (eq point-neighbors t))
                 (point-neighbors mesh) point-neighbors)
           (declare ((simple-array array-index (*)) neighbors)
                    ((simple-array a:array-index (*)) offsets))
           (loop for pid below n-points
                 unless (null (maybe-enqueue pid))
                   do (loop for pid = (dequeue)
                            until (null pid)
                            do (loop for noff from (aref offsets pid)
                                       below (aref offsets (1+ pid))
                                     do (maybe-enqueue (aref neighbors noff))))
                      (incf n-components)
                      (clear-queue)))
         ;; Separate
         (loop with cell-length fixnum = (points-per-cell mesh)
               for component of-type a:array-length below n-components
               collect (extract mesh :cells (lambda (cid)
                                              (declare (array-index cid))
                                              (let ((pid (aref cells (* cid cell-length))))
                                                (eql component (aref components pid)))))))))))

;;;** Triangle meshes

(defsection @mesh-triangle (:title "Triangle meshes")
  (triangle-mesh class)
  (make-triangle-mesh function)
  (points-per-cell (method () (triangle-mesh)))
  (bounds (method () (triangle-mesh)))
  (area (method () (triangle-mesh)))
  (volume (method () (triangle-mesh)))
  (point-distances (method () (triangle-mesh function)))
  (cell-distances (method () (triangle-mesh function))))

(defclass triangle-mesh (unstructured-mesh) ()
  (:documentation "Triangle mesh."))

(defun make-triangle-mesh (points cells &key (point-data (make-hash-table :test 'equal))
                                          (cell-data (make-hash-table :test 'equal)))
  "Make a triangle mesh from POINTS and CELLS.
If CELLS is NIL, indexate the unindexed triangle mesh stored in POINTS."
  (make-homogeneous-mesh 'triangle-mesh points cells point-data cell-data))

(defmethod points-per-cell ((type (eql 'triangle-mesh)))
  3)

(defmethod points-per-cell ((mesh triangle-mesh))
  3)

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

(defmethod area ((mesh triangle-mesh))
  "Compute the area of MESH."
  (declare (optimize speed))
  (loop with points of-type (simple-array double-float (*)) = (points mesh)
        with cells of-type (simple-array array-index (*)) = (cells mesh)
        for ci below (length cells) by 3
        for p0 = (* 3 (aref cells (+ 0 ci)))
        for p1 = (* 3 (aref cells (+ 1 ci)))
        for p2 = (* 3 (aref cells (+ 2 ci)))
        for x0 = (aref points (+ 0 p0))
        for y0 = (aref points (+ 1 p0))
        for z0 = (aref points (+ 2 p0))
        for x1 = (- (aref points (+ 0 p1)) x0)
        for y1 = (- (aref points (+ 1 p1)) y0)
        for z1 = (- (aref points (+ 2 p1)) z0)
        for x2 = (- (aref points (+ 0 p2)) x0)
        for y2 = (- (aref points (+ 1 p2)) y0)
        for z2 = (- (aref points (+ 2 p2)) z0)
        ;; cross product
        for xr = (- (* y1 z2) (* z1 y2))
        for yr = (- (* z1 x2) (* x1 z2))
        for zr = (- (* x1 y2) (* y1 x2))
        sum (sqrt (+ (* xr xr) (* yr yr) (* zr zr)))
          into result double-float
        finally (return (/ result 2d0))))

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
  (make-tetrahedral-mesh function)
  (points-per-cell (method () (tetrahedral-mesh))))

(defclass tetrahedral-mesh (unstructured-mesh) ()
  (:documentation "Tetrahedral mesh."))

(defun make-tetrahedral-mesh (points cells &key (point-data (make-hash-table :test 'equal))
                                             (cell-data (make-hash-table :test 'equal)))
  "Make a tetrahedral mesh from POINTS and CELLS.
If CELLS is NIL, indexate the unindexed tetrahedral mesh stored in
POINTS."
  (make-homogeneous-mesh 'tetrahedral-mesh points cells point-data cell-data))

(defmethod points-per-cell ((type (eql 'tetrahedral-mesh)))
  4)

(defmethod points-per-cell ((mesh tetrahedral-mesh))
  4)
