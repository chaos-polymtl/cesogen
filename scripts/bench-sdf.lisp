;;;; bench-sdf.lisp — Benchmark Cesogen SDF performance
;;;;
;;;; SPDX-FileCopyrightText: Copyright (c) 2023 Paul A. Patience <paul@apatience.com>
;;;; SPDX-License-Identifier: MIT

;;;* Package definition

(uiop:define-package #:cesogen/scripts/bench-sdf
  (:use #:common-lisp)
  (:local-nicknames (#:mesh #:cesogen/mesh)
                    (#:proximity #:cesogen/proximity)
                    (#:serdes #:cesogen/serdes))
  (:import-from #:alexandria #:array-index #:array-length))
(in-package #:cesogen/scripts/bench-sdf)

;;;* Implementation

(declaim (ftype (function (mesh:uniform-mesh function)
                          (values (simple-array double-float (*)) &optional))
                compute-grid-values))
(defun compute-grid-values (mesh field)
  (let* ((origin (mesh:origin mesh))
         (spacing (mesh:spacing mesh))
         (dimensions (mesh:dimensions mesh))
         (values (make-array (* (aref dimensions 0)
                                (aref dimensions 1)
                                (aref dimensions 2))
                             :element-type 'double-float)))
    (declare ((simple-array double-float (3)) origin spacing)
             ((simple-array array-length (3)) dimensions))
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
          (incf (aref point 2) (aref spacing 2)))))
    values))

(defun bench-sdf (model dimensions)
  (let* ((mesh (serdes:deserialize model))
         (bounds (mesh:bounds mesh))
         (grid (mesh:make-uniform-mesh bounds :dimensions dimensions))
         (sdf (proximity:distance-function mesh)))
    (with-open-stream (*trace-output*
                       (make-echo-stream *trace-output* *standard-output*))
      (time (compute-grid-values grid sdf)))
    nil))

;;;* Results

#+(or) (bench-sdf #p"/tmp/bunny.obj" #(300 240 300))
;;; Evaluation took:
;;;   25.042 seconds of real time
;;;   25.044044 seconds of total run time (24.874219 user, 0.169825 system)
;;;   [ Real times consist of 0.030 seconds GC time, and 25.012 seconds non-GC time. ]
;;;   [ Run times consist of 0.029 seconds GC time, and 25.016 seconds non-GC time. ]
;;;   100.01% CPU
;;;   42,493,744,833 processor cycles
;;;   863,979,712 bytes consed
