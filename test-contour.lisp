;;;; test-contour.lisp — Test contouring SDFs
;;;;
;;;; SPDX-FileCopyrightText: Copyright (c) 2024 Paul A. Patience <paul@apatience.com>
;;;; SPDX-License-Identifier: MIT

;;;* Package definition

(uiop:define-package #:cesogen/test-contour
  (:use #:common-lisp)
  (:local-nicknames (#:mesh #:cesogen/mesh)
                    (#:f #:cesogen/fields)
                    (#:serdes #:cesogen/serdes))
  (:import-from #:cesogen/contour #:contour #:polygonize/tmc)
  (:import-from #:cesogen/tpms)
  (:import-from #:alexandria #:array-length)
  (:import-from #:try)
  (:import-from #:nibbles)
  (:import-from #:pathname-utils)
  (:import-from #:trivial-benchmark)    ; temporary
  (:export #:test-contour))
(in-package #:cesogen/test-contour)

;;;* Left to do
;;;
;;; TODO: Eventually need to store the raw SDFs, in case the SDF
;;; generation changes.
;;;
;;; TODO: Ugh, it seems test-serdes fails.

;;;* Implementation
;;;** Helpers

(defvar *data-directory* (uiop:subpathname uiop:*temporary-directory* "cesogen/testdata/"))
(ensure-directories-exist *data-directory*) ; Eventually it will be in the Cesogen directory.

(defvar *update-golden* nil)

(defvar *reference-program*
  (uiop:subpathname (user-homedir-pathname) "polymtl/external/tmc/mc/tmc"))

(defvar *reference-skull-file*
  (uiop:subpathname (user-homedir-pathname) "polymtl/external/tmc/mc/skull128.bin"))

(defvar *converted-reference-skull-file* (uiop:subpathname *data-directory* "skull128.bin"))

(defvar *compare-to-reference* nil)     ; Compare also to (C++) reference implementation

(defun serialize-f64-sdf (grid field output)
  (uiop:with-output-file (output output :element-type '(unsigned-byte 8) :if-exists :supersede)
    (nibbles:write-ub32/le-sequence (mesh:dimensions grid) output)
    (nibbles:write-ieee-double/le-sequence (mesh:bounds grid) output)
    (nibbles:write-ieee-double/le-sequence field output)))

(defun parse-f64-sdf (input)
  (uiop:with-input-file (input input :element-type '(unsigned-byte 8))
    (let ((dimensions (nibbles:read-ub32/le-sequence 'vector input 3))
          (bounds (nibbles:read-ieee-double/le-sequence 'vector input 6)))
      (values
       (mesh:make-uniform-mesh bounds :dimensions dimensions)
       (nibbles:read-ieee-double/le-sequence 'vector input (reduce #'* dimensions))))))

(defun parse-medical-ub16-sdf (input)
  (uiop:with-input-file (input input :element-type '(unsigned-byte 8))
    (let ((dimensions (nibbles:read-ub16/le-sequence 'vector input 3))
          (spacing (nibbles:read-ieee-single/le-sequence 'vector input 3)))
      (values
       (mesh:make-uniform-mesh #(0 0 0) :dimensions dimensions :spacing spacing)
       (map '(vector double-float) (lambda (x) (coerce x 'double-float))
            (nibbles:read-ub16/le-sequence 'vector input (reduce #'* dimensions)))))))

(defun contour* (grid field isovalue)
  (multiple-value-bind (points cells) (polygonize/tmc field grid isovalue)
    (mesh:make-triangle-mesh points cells)))

(defun mesh-data (mesh)
  (concatenate 'vector (mesh:points mesh) (mesh:cells mesh)))

(defun normalize-grid+field (grid field &key close-ends)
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
    (unless close-ends
      (return-from normalize-grid+field
        (values grid values)))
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
      (values (make-instance
               'mesh:uniform-mesh
               :origin (map '(vector double-float) #'- origin spacing)
               :spacing spacing
               :dimensions (make-array 3 :element-type 'array-length
                                         :initial-contents (list nc nr ns)))
              closed-values))))

(defun check-mesh-aux (mesh test-name field-file golden-file isovalue)
  (let ((output-file (uiop:subpathname *data-directory*
                                       (concatenate 'string test-name "-output")
                                       :type "off"))
        (expected-file (uiop:subpathname *data-directory*
                                         (concatenate 'string test-name "-expected")
                                         :type "off"))
        (golden-mesh (serdes:deserialize golden-file)))
    (cond ((equalp (mesh-data mesh) (mesh-data golden-mesh))
           (uiop:delete-file-if-exists output-file)
           (uiop:delete-file-if-exists expected-file))
          (t
           (serdes:serialize mesh output-file)
           (serdes:serialize golden-mesh expected-file)
           (return-from check-mesh-aux nil)))
    (unless *compare-to-reference*
      (return-from check-mesh-aux t))
    (let ((reference-file (uiop:subpathname *data-directory*
                                            (concatenate 'string test-name "-reference")
                                            :type "off")))
      (uiop:run-program
       (let ((*read-default-float-format* 'double-float))
         (list *reference-program*
               (pathname-utils:native-namestring field-file)
               (princ-to-string (coerce isovalue 'double-float))
               (pathname-utils:native-namestring reference-file))))
      ;; Note: the points (not triangles) will be different because the
      ;; mesh file formats are text-based, so the precision is variable;
      ;; also there might be some floating point differences in the
      ;; computations, and even just deserializing the Lisp-generated
      ;; field data results in a small variance.
      (cond ((equalp (mesh:cells mesh) (mesh:cells (serdes:deserialize reference-file)))
             (uiop:delete-file-if-exists output-file)
             t)
            (t
             (serdes:serialize mesh output-file)
             nil)))))

(defun check-mesh (grid field test-name &key close-ends (isovalue 0d0))
  (multiple-value-bind (grid field)
      (normalize-grid+field grid field :close-ends close-ends)
    (let ((field-file (uiop:subpathname *data-directory*
                                        (concatenate 'string test-name "-field")
                                        :type "bin"))
          (golden-file (uiop:subpathname *data-directory*
                                         (concatenate 'string test-name "-golden")
                                         :type "ply"))
          (mesh (contour* grid field isovalue)))
      (when *update-golden*
        ;; Deserializing from the field data results in some floating
        ;; point variance which causes the comparison to fail.
        ;; I do not know what causes the variance.
        (serialize-f64-sdf grid field field-file)
        (serdes:serialize mesh golden-file)
        (return-from check-mesh t))
      (check-mesh-aux mesh test-name field-file golden-file isovalue))))

(defun check-skull-mesh (test-name &key close-ends (isovalue 0d0))
  (assert (null close-ends))            ; Fails for now
  (let ((field-file *converted-reference-skull-file*))
    (multiple-value-bind (grid field) (parse-f64-sdf field-file)
      (let ((golden-file (uiop:subpathname *data-directory*
                                           (concatenate 'string test-name "-golden")
                                           :type "ply"))
            (mesh (contour* grid field isovalue)))
        (when *update-golden*
          (serdes:serialize mesh golden-file)
          (return-from check-skull-mesh t))
        (check-mesh-aux mesh test-name field-file golden-file isovalue)))))

;;;** Tests

;;; 1. Generate a bunch of data files.
;;;    Basically, if I can confirm the results are the same as the C++ implementation,
;;;    then it is fine.
;;;    But the idea is I'd rather compare directly to the Lisp, so that I don't
;;;    have to run the C++ implementation.

;;; TODO: Try a bunch of isovalues on the skull.
;;;
;;; TODO: At least the existing isovalues on the skull.
;;; All the different TPMSs.
;;; Not sure how to combine everything...
;;; Eventually I need to check that all the cases are being hit in the code.

(try:deftest test-contour/gyroid ()
  (try:is (check-mesh
           (mesh:make-uniform-mesh #(0 0 0 1 1 1) :dimensions #(40 40 40))
           #'cesogen/tpms:gyroid
           "plain-gyroid" :close-ends t))
  (try:is (check-mesh
           (mesh:make-uniform-mesh #(-1 -1 -1 1 1 1) :spacing #(0.03 0.03 0.03))
           (f:generate-sdf '("box" "gyroid"
                             "scale" "0.49751243,0.49751243,0.49751243"
                             "dilate" "0.55"))
           "scaled-gyroid" :close-ends t)))

;;; TODO: Reference implementation fails with 12 and 12.1 isovalues on the skull.
;;; Need to port rest of reference MATLAB code.
(try:deftest test-contour/skull ()
  (when *update-golden*
    (multiple-value-bind (grid field) (parse-medical-ub16-sdf *reference-skull-file*)
      (serialize-f64-sdf grid field *converted-reference-skull-file*)))
  (try:is (check-skull-mesh "skull-162p61" :isovalue 162.61d0))
  (try:is (check-skull-mesh "skull-801p3" :isovalue 801.3d0))
  (try:is (check-skull-mesh "skull-1003p4" :isovalue 1003.4d0))
  (try:is (check-skull-mesh "skull-1233p6" :isovalue 1233.6d0)))

(try:deftest test-contour ()
  (test-contour/gyroid)
  (test-contour/skull))

#+(or)                                  ; 74 ms
(multiple-value-bind (grid field)
    (normalize-grid+field
     (mesh:make-uniform-mesh #(-1 -1 -1 1 1 1) :spacing #(0.03 0.03 0.03))
     (f:generate-sdf '("box" "gyroid"
                       "scale" "0.49751243,0.49751243,0.49751243"
                       "dilate" "0.55"))
     :close-ends t)
  (time (contour* grid field 0d0)))

#+(or)                                  ; 269 ms
(uiop:with-temporary-file (:pathname pathname :type "off")
  (uiop:run-program
   (let ((*read-default-float-format* 'double-float))
     (list *reference-program*
           (pathname-utils:native-namestring
            (uiop:subpathname *data-directory* "scaled-gyroid-field.bin"))
           "0.0"
           (pathname-utils:native-namestring pathname)))
   :output *standard-output*))

#+(or)                                  ; 290 ms
(multiple-value-bind (grid field) (parse-f64-sdf *converted-reference-skull-file*)
  (time (contour* grid field 801.3d0)))

#+(or)
(multiple-value-bind (grid field) (parse-f64-sdf *converted-reference-skull-file*)
  (benchmark:with-timing (20)
    (contour* grid field 801.3d0)))

#+(or)                                  ; 940 ms
(uiop:with-temporary-file (:pathname pathname :type "off")
  (uiop:run-program
   (let ((*read-default-float-format* 'double-float))
     (list *reference-program*
           (pathname-utils:native-namestring *converted-reference-skull-file*)
           "801.3"
           (pathname-utils:native-namestring pathname)))
   :output *standard-output*))

#+(or) (let ((*update-golden* t)) (test-contour))
#+(or) (let ((*compare-to-reference* t)) (test-contour))
