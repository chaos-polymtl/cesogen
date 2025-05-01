;;;; test-serdes.lisp — Test serializing and deserializing meshes
;;;;
;;;; SPDX-FileCopyrightText: Copyright (c) 2023 Paul A. Patience <paul@apatience.com>
;;;; SPDX-License-Identifier: MIT

;;;* Package definition

(uiop:define-package #:cesogen/test-serdes
  (:use #:common-lisp)
  (:local-nicknames (#:mesh #:cesogen/mesh)
                    (#:contour #:cesogen/contour)
                    (#:serdes #:cesogen/serdes))
  (:import-from #:cesogen/tpms)
  (:import-from #:try)
  (:import-from #:nibbles)
  (:import-from #:trivial-octet-streams)
  (:import-from #:flexi-streams)
  (:export #:test-serdes))
(in-package #:cesogen/test-serdes)

;;;* Implementation
;;;** Helpers

(defun parse (input format &rest format-args)
  (etypecase input
    (string
     (with-input-from-string (input (apply #'format nil input format-args))
       (serdes:deserialize input :format format)))
    ((or stream pathname)
     (serdes:deserialize input :format format))))

(defun serialize-round-trip (mesh format)
  (uiop:with-temporary-file (:pathname file)
    (serdes:serialize mesh file :format format)
    (serdes:deserialize file :format (if (listp format) (first format) format))))

(defun parse-obj (input &rest format-args)
  (apply #'parse input :obj format-args))

(defun parse-off (input &rest format-args)
  (apply #'parse input :off format-args))

(defun parse-off* (header &optional (data #()) &rest header-format-args)
  (let ((buffer (trivial-octet-streams:make-octet-output-stream)))
    (when (plusp (length header))
      (write-sequence (map 'vector #'char-code
                           (apply #'format nil header header-format-args))
                      buffer))
    (loop for data across data do
      (etypecase data
        (integer (nibbles:write-ub32/be data buffer))
        (real (nibbles:write-ieee-single/be data buffer))))
    (let ((input (flexi-streams:make-flexi-stream
                  (trivial-octet-streams:make-octet-input-stream
                   (trivial-octet-streams:get-output-stream-octets buffer))
                  :external-format :utf-8)))
      (unwind-protect (serdes:deserialize input :format :off)
        (close input)))))

(defvar *stl-file*)

(defun parse-stl (input &rest format-args)
  (etypecase input
    (string
     (uiop:with-output-file (stream *stl-file* :element-type 'character
                                               :if-exists :supersede)
       (apply #'format stream input format-args))
     (serdes:deserialize *stl-file* :format :stl))
    ((vector (unsigned-byte 8))
     (uiop:with-output-file (stream *stl-file* :element-type '(unsigned-byte 8)
                                               :if-exists :supersede)
       (write-sequence input stream))
     (serdes:deserialize *stl-file* :format :stl))
    ((or stream pathname)
     (serdes:deserialize input :format :stl))))

(defun parse-stl* (header data &rest header-format-args)
  (let ((buffer (trivial-octet-streams:make-octet-output-stream)))
    (let ((header (if (stringp header)
                      (map 'vector #'char-code
                           (apply #'format nil header header-format-args))
                      header))
          (end (min 80 (length header))))
      (write-sequence header buffer :end end)
      (write-sequence (make-array (- 80 end)) buffer))
    (loop for i below (length data) do
      (etypecase (aref data i)
        ((eql :u16) (incf i) (nibbles:write-ub16/le (aref data i) buffer))
        (integer (nibbles:write-ub32/le (aref data i) buffer))
        (real (nibbles:write-ieee-single/le (aref data i) buffer))))
    (parse-stl (trivial-octet-streams:get-output-stream-octets buffer))))

(defun mesh-data (mesh)
  (concatenate 'vector (mesh:points mesh) (mesh:cells mesh)))

(defun gyroid ()
  (contour:contour
   (mesh:make-uniform-mesh #(-1 -1 -1 1 1 1) :dimensions #(20 20 20))
   #'cesogen/tpms:gyroid))

;;;** Tests

;;; REVIEW
(try:deftest test-serdes/deserialize-obj ()
  (try:is (equalp (mesh-data (parse-obj "")) #()))
  (try:is (equalp (mesh-data (parse-obj "v 1 2 3  v 4 5 6f 1 1 1")) #(1d0 2d0 3d0 4d0 5d0 6d0 0 0 0)))
  (try:is (equalp (mesh-data (parse-obj "a")) #()))
  (try:is (equalp (mesh-data (parse-obj "v 1 2 3")) #(1d0 2d0 3d0)))
  (try:is (equalp (mesh-data (parse-obj "v 1.0e0 2.0e0 3.0e0")) #(1d0 2d0 3d0)))
  (try:is (equalp (mesh-data (parse-obj "#~%#~%v 1 2 3")) #(1d0 2d0 3d0)))
  (try:is (equalp (mesh-data (parse-obj " v 1 2 3")) #(1d0 2d0 3d0)))
  (try:is (equalp (mesh-data (parse-obj "v 1 2 3~%")) #(1d0 2d0 3d0)))
  (try:is (equalp (mesh-data (parse-obj "v 1 2 3 ")) #(1d0 2d0 3d0)))
  (try:is (equalp (mesh-data (parse-obj "v 1 2 3#")) #(1d0 2d0 3d0)))
  (try:is (equalp (mesh-data (parse-obj "v 1 2 3 #")) #(1d0 2d0 3d0)))
  (try:is (equalp (mesh-data (parse-obj "v 1 2 3 4")) #(1d0 2d0 3d0)))
  (try:is (equalp (mesh-data (parse-obj "v 1 2 3")) #(1d0 2d0 3d0)))
  (try:is (equalp (mesh-data (parse-obj "~%~%v 1 2 3")) #(1d0 2d0 3d0)))
  (try:is (equalp (mesh-data (parse-obj "v 1 2 3")) #(1d0 2d0 3d0)))
  (try:is (equalp (mesh-data (parse-obj "v 1 2 3~%f 1")) #(1d0 2d0 3d0)))
  (try:is (equalp (mesh-data (parse-obj "v 1 2 3~%f 1 1")) #(1d0 2d0 3d0)))
  (try:is (equalp (mesh-data (parse-obj "v 1 2 3~%~%f 1 1 1")) #(1d0 2d0 3d0 0 0 0)))
  (try:is (equalp (mesh-data (parse-obj "v 1 2 3~%f 1 1 1")) #(1d0 2d0 3d0 0 0 0)))
  (try:signals (error) (parse-obj "v 1 2 3~%f 1 1 2"))
  (try:is (equalp (mesh-data (parse-obj "v 1 2 3~%f 1/ 1 1")) #(1d0 2d0 3d0 0 0 0)))
  (try:is (equalp (mesh-data (parse-obj "v 1 2 3~%f 1 1 1 1")) #(1d0 2d0 3d0)))
  (try:is (equalp (mesh-data (parse-obj "v 1 2 3~%f 1 1 1#")) #(1d0 2d0 3d0 0 0 0)))
  (try:is (equalp (mesh-data (parse-obj "v 1 2 3~%f 1 1 1 #")) #(1d0 2d0 3d0 0 0 0)))
  (try:is (equalp (mesh-data (parse-obj "v 1 2 3~%f 1 1 1 a")) #(1d0 2d0 3d0)))
  (try:signals (error) (parse-obj "~C~C~C" #\Return #\Linefeed #\Return))
  (try:signals (error) (parse-obj "v"))
  (try:signals (error) (parse-obj "v~%"))
  (try:signals (error) (parse-obj "v a"))
  (try:signals (error) (parse-obj "v 1 2 3~%f a"))
  (try:signals (error) (parse-obj "v 1 2 3~%f 0"))
  (try:signals (error) (parse-obj "v 1"))
  (try:signals (error) (parse-obj "v 1 2"))
  (try:signals (error) (parse-obj "v 1~A 2 3" (make-string 127 :initial-element #\0)))
  (try:signals (error) (parse-obj "v 1 2 3~%f"))

  ;; Real data
  (let* ((mesh (gyroid))
         (data (mesh-data mesh)))
    (try:is (equalp (mesh-data (serialize-round-trip mesh :obj)) data))))

(try:deftest test-serdes/deserialize-off ()
  ;; Basic cases
  (try:signals (error) (parse-off ""))
  (try:is (equalp (mesh-data (parse-off "0 0")) #()))
  (try:signals (error) (parse-off "1 0"))
  (try:is (equalp (mesh-data (parse-off "1 0~%1 2 3")) #(1d0 2d0 3d0)))
  (try:signals (error) (parse-off "0 1"))
  (try:is (equalp (mesh-data (parse-off "0 1~%0")) #()))
  (try:signals (error) (parse-off "0 1~%3 0 0 0"))
  (try:signals (error) (parse-off "3"))
  (try:is (equalp (mesh-data (parse-off "3~%0 0")) #()))
  (try:is (equalp (mesh-data (parse-off "3~%1 0~%1 2 3")) #(1d0 2d0 3d0)))
  (try:signals (error) (parse-off "OFF"))
  (try:is (equalp (mesh-data (parse-off "OFF~%0 0")) #()))
  (try:is (equalp (mesh-data (parse-off "OFF~%1 0~%1 2 3")) #(1d0 2d0 3d0)))
  (try:is (equalp (mesh-data (parse-off "OFF~%1 0~%1.0 2.0 3.0")) #(1d0 2d0 3d0)))
  (try:is (equalp (mesh-data (parse-off "OFF~%1 1~%1 2 3~%0")) #(1d0 2d0 3d0)))
  (try:is (equalp (mesh-data (parse-off "OFF~%1 1~%1 2 3~%3 0 0 0")) #(1d0 2d0 3d0 0 0 0)))
  (try:signals (error) (parse-off* "OFF BINARY"))
  (try:signals (error) (parse-off "OFF BINARY~%0 0"))
  (try:is (equalp (mesh-data (parse-off* "OFF BINARY~%" #(0 0 0))) #()))
  (try:is (equalp (mesh-data (parse-off* "nOFF BINARY~%" #(3 0 0 0))) #()))
  (try:is (equalp (mesh-data (parse-off* "OFF BINARY~%" #(1 0 0 1f0 2f0 3f0))) #(1d0 2d0 3d0)))
  (try:is (equalp (mesh-data (parse-off* "OFF BINARY~%" #(1 1 0 1f0 2f0 3f0 0 0))) #(1d0 2d0 3d0)))
  (try:is (equalp (mesh-data (parse-off* "OFF BINARY~%" #(1 1 0 1f0 2f0 3f0 3 0 0 0 0))) #(1d0 2d0 3d0 0 0 0)))

  ;; Whitespace and comments before data
  (try:signals (error) (parse-off "~C0 0" #\Return))
  (try:signals (error) (parse-off "~%~C~%0 0" #\Return))
  (try:is (equalp (mesh-data (parse-off "~%0 0")) #()))
  (try:is (equalp (mesh-data (parse-off "~C~%0 0" #\Return)) #()))
  (try:is (equalp (mesh-data (parse-off "~%~%0 0")) #()))
  (try:is (equalp (mesh-data (parse-off "~C~%~C~%0 0" #\Return #\Return)) #()))
  (try:signals (error) (parse-off "OFF~C0 0" #\Return))
  (try:signals (error) (parse-off* "OFF BINARY~C" #(0 0 0) #\Return))
  (try:is (equalp (mesh-data (parse-off "OFF~C~%0 0" #\Return)) #()))
  (try:is (equalp (mesh-data (parse-off* "OFF BINARY~C~%" #(0 0 0) #\Return)) #()))
  (try:is (equalp (mesh-data (parse-off "~%OFF~%0 0")) #()))
  (try:is (equalp (mesh-data (parse-off "OFF~%~%0 0")) #()))
  (try:is (equalp (mesh-data (parse-off "#~%0 0")) #()))
  (try:is (equalp (mesh-data (parse-off "#~%OFF~%0 0")) #()))
  (try:is (equalp (mesh-data (parse-off "OFF~%#~%0 0")) #()))
  (try:is (equalp (mesh-data (parse-off "OFF#~%0 0")) #()))
  (try:is (equalp (mesh-data (parse-off "OFF #~%0 0")) #()))
  (try:signals (error) (parse-off "OFFtrailing~%0 0"))
  (try:is (equalp (mesh-data (parse-off "OFF trailing~%0 0")) #()))
  (try:is (equalp (mesh-data (parse-off* "OFF BINARY#~%" #(0 0 0))) #()))
  (try:is (equalp (mesh-data (parse-off* "OFF BINARY #~%" #(0 0 0))) #()))
  (try:signals (error) (parse-off* "OFF BINARYtrailing~%" #(0 0 0)))
  (try:is (equalp (mesh-data (parse-off* "OFF BINARY trailing~%" #(0 0 0))) #()))

  ;; Headers
  (try:is (equalp (mesh-data (parse-off "OFF~%0 0")) #()))
  (try:is (equalp (mesh-data (parse-off "nOFF~%3~%0 0")) #()))
  (try:is (equalp (mesh-data (parse-off "4OFF~%0 0")) #()))
  (try:is (equalp (mesh-data (parse-off "4nOFF~%3~%0 0")) #()))
  (try:is (equalp (mesh-data (parse-off "NOFF~%0 0")) #()))
  (try:is (equalp (mesh-data (parse-off "NnOFF~%3~%0 0")) #()))
  (try:is (equalp (mesh-data (parse-off "N4OFF~%0 0")) #()))
  (try:is (equalp (mesh-data (parse-off "N4nOFF~%3~%0 0")) #()))
  (try:is (equalp (mesh-data (parse-off "COFF~%0 0")) #()))
  (try:is (equalp (mesh-data (parse-off "CnOFF~%3~%0 0")) #()))
  (try:is (equalp (mesh-data (parse-off "C4OFF~%0 0")) #()))
  (try:is (equalp (mesh-data (parse-off "C4nOFF~%3~%0 0")) #()))
  (try:is (equalp (mesh-data (parse-off "CNOFF~%0 0")) #()))
  (try:is (equalp (mesh-data (parse-off "CNnOFF~%3~%0 0")) #()))
  (try:is (equalp (mesh-data (parse-off "CN4OFF~%0 0")) #()))
  (try:is (equalp (mesh-data (parse-off "CN4nOFF~%3~%0 0")) #()))
  (try:is (equalp (mesh-data (parse-off "STOFF~%0 0")) #()))
  (try:is (equalp (mesh-data (parse-off "STnOFF~%3~%0 0")) #()))
  (try:is (equalp (mesh-data (parse-off "ST4OFF~%0 0")) #()))
  (try:is (equalp (mesh-data (parse-off "ST4nOFF~%3~%0 0")) #()))
  (try:is (equalp (mesh-data (parse-off "STNOFF~%0 0")) #()))
  (try:is (equalp (mesh-data (parse-off "STNnOFF~%3~%0 0")) #()))
  (try:is (equalp (mesh-data (parse-off "STN4OFF~%0 0")) #()))
  (try:is (equalp (mesh-data (parse-off "STN4nOFF~%3~%0 0")) #()))
  (try:is (equalp (mesh-data (parse-off "STCOFF~%0 0")) #()))
  (try:is (equalp (mesh-data (parse-off "STCnOFF~%3~%0 0")) #()))
  (try:is (equalp (mesh-data (parse-off "STC4OFF~%0 0")) #()))
  (try:is (equalp (mesh-data (parse-off "STC4nOFF~%3~%0 0")) #()))
  (try:is (equalp (mesh-data (parse-off "STCNOFF~%0 0")) #()))
  (try:is (equalp (mesh-data (parse-off "STCNnOFF~%3~%0 0")) #()))
  (try:is (equalp (mesh-data (parse-off "STCN4OFF~%0 0")) #()))
  (try:is (equalp (mesh-data (parse-off "STCN4nOFF~%3~%0 0")) #()))
  (try:signals (error) (parse-off "n4OFF~%3~%0 0"))
  (try:signals (error) (parse-off "NCOFF~%0 0"))

  ;; Trailing point data
  (try:signals (error) (parse-off "4~%0 0"))
  (try:signals (error) (parse-off "nOFF~%4~%0 0"))
  (try:signals (error) (parse-off* "nOFF BINARY~%" #(4 0 0 0)))
  (try:is (equalp (mesh-data (parse-off "4OFF~%1 1~%1 2 3 4~%0")) #(1d0 2d0 3d0)))
  (try:is (equalp (mesh-data (parse-off* "4OFF BINARY~%" #(1 1 0 1f0 2f0 3f0 4f0 0 0))) #(1d0 2d0 3d0)))
  (try:signals (error) (parse-off* "4OFF BINARY~%" #(1 1 0 1f0 2f0 3f0 0 0)))
  (try:is (equalp (mesh-data (parse-off "NOFF~%1 1~%1 2 3 4 5 6~%0")) #(1d0 2d0 3d0)))
  (try:is (equalp (mesh-data (parse-off* "NOFF BINARY~%" #(1 1 0 1f0 2f0 3f0 4f0 5f0 6f0 0 0))) #(1d0 2d0 3d0)))
  (try:signals (error) (parse-off* "NOFF BINARY~%" #(1 1 0 1f0 2f0 3f0 4f0 5f0 0 0)))
  (try:is (equalp (mesh-data (parse-off "COFF~%1 1~%1 2 3 4 5 6 7~%0")) #(1d0 2d0 3d0)))
  (try:is (equalp (mesh-data (parse-off* "COFF BINARY~%" #(1 1 0 1f0 2f0 3f0 4f0 5f0 6f0 7f0 0 0))) #(1d0 2d0 3d0)))
  (try:signals (error) (parse-off* "COFF BINARY~%" #(1 1 0 1f0 2f0 3f0 4f0 5f0 6f0 0 0)))
  (try:is (equalp (mesh-data (parse-off "STOFF~%1 1~%1 2 3 4 5~%0")) #(1d0 2d0 3d0)))
  (try:is (equalp (mesh-data (parse-off* "STOFF BINARY~%" #(1 1 0 1f0 2f0 3f0 4f0 5f0 0 0))) #(1d0 2d0 3d0)))
  (try:signals (error) (parse-off* "STOFF BINARY~%" #(1 1 0 1f0 2f0 3f0 4f0 0 0)))
  (try:is (equalp (mesh-data (parse-off "STCNOFF~%1 1~%1 2 3 4 5 6 7 8 9 10 11 12~%0")) #(1d0 2d0 3d0)))
  (try:is (equalp (mesh-data (parse-off* "STCNOFF BINARY~%" #(1 1 0 1f0 2f0 3f0 4f0 5f0 6f0 7f0 8f0 9f0 10f0 11f0 12f0 0 0))) #(1d0 2d0 3d0)))
  (try:signals (error) (parse-off* "STCNOFF BINARY~%" #(1 1 0 1f0 2f0 3f0 4f0 5f0 6f0 7f0 8f0 9f0 10f0 11f0 0 0)))

  ;; Trailing polygon data
  (try:is (equalp (mesh-data (parse-off "OFF~%1 1~%1 2 3~%0 1 2 3 4")) #(1d0 2d0 3d0)))
  (try:is (equalp (mesh-data (parse-off* "OFF BINARY~%" #(1 1 0 1f0 2f0 3f0 0 4 1 2 3 4))) #(1d0 2d0 3d0)))
  ;; Succeeds only because CL:READ-SEQUENCE does not signal EOF.
  (try:is (equalp (mesh-data (parse-off* "OFF BINARY~%" #(1 1 0 1f0 2f0 3f0 0 4 1 2 3))) #(1d0 2d0 3d0)))
  (try:signals (error) (parse-off* "OFF BINARY~%" #(1 2 0 1f0 2f0 3f0 0 4 1 2 3 0 4 1 2 3 4)))

  ;; Real data
  (let* ((mesh (gyroid))
         (data (mesh-data mesh)))
    (try:is (equalp (mesh-data (serialize-round-trip mesh '(:off :text))) data))
    (try:is (equalp (mesh-data (serialize-round-trip mesh '(:off :binary))) data))))

;;; TODO: Add more tests.
(try:deftest test-serdes/deserialize-ply ()
  ;; Real data
  (let* ((mesh (gyroid))
         (data (mesh-data mesh)))
    (try:is (equalp (mesh-data (serialize-round-trip mesh '(:ply :binary))) data))
    (try:is (equalp (mesh-data (serialize-round-trip mesh '(:ply :text))) data))))

;;; For interactively running individual STL tests.
#+(or)
(uiop:with-temporary-file (:pathname pathname :type "stl" :keep t)
  (setf *stl-file* pathname))
#+(or)
(progn (delete-file *stl-file*) (makunbound '*stl-file*))

;;; TODO: Add more tests — but they are so verbose…
;;; Also, the parsing logic is mostly the same as the other formats,
;;; which are more exhaustively tested above.
(try:deftest test-serdes/deserialize-stl ()
  (uiop:with-temporary-file (:pathname *stl-file* :type "stl")
    (try:signals (error) (parse-stl ""))
    (try:is (equalp (mesh-data (parse-stl "solid~%endsolid")) #()))
    (try:is (equalp (mesh-data (parse-stl "solid~%facet normal~%outer loop~@
                                           vertex 1 2 3~%vertex 4 5 6~%vertex 7 8 9~@
                                           endloop~%endfacet~%endsolid"))
                    #(1d0 2d0 3d0 4d0 5d0 6d0 7d0 8d0 9d0 0 1 2)))

    (try:signals (error) (parse-stl* "" #()))
    (try:is (equalp (mesh-data (parse-stl* "" #(0))) #()))
    (try:is (equalp (mesh-data (parse-stl* "" #(1 0f0 0f0 0f0 1f0 2f0 3f0 4f0 5f0 6f0 7f0 8f0 9f0 :u16 0)))
                    #(1d0 2d0 3d0 4d0 5d0 6d0 7d0 8d0 9d0 0 1 2)))
    (try:signals (error) (parse-stl* "" #(1 0f0 0f0 0f0 1f0 2f0 3f0 4f0 5f0 6f0 7f0 8f0 9f0))))

  ;; Real data
  (let* ((mesh (gyroid))
         ;; Normalize order of points.
         (data (let* ((points (mesh:points mesh))
                      (cells (mesh:cells mesh))
                      (unindexed-cells (make-array (* 3 (length cells))
                                                   :element-type 'double-float)))
                 (loop with i = 0 with j = 0 while (< i (length unindexed-cells)) do
                   (loop repeat 3 do
                     (replace unindexed-cells points :start1 i :end1 (+ i 3)
                                                     :start2 (* 3 (aref cells j)))
                     (incf i 3)
                     (incf j)))
                 (mesh-data (mesh:make-triangle-mesh unindexed-cells nil)))))
    (try:is (equalp (mesh-data (serialize-round-trip mesh '(:stl :binary))) data))
    (try:is (equalp (mesh-data (serialize-round-trip mesh '(:stl :text))) data))))

(try:deftest test-serdes ()
  (test-serdes/deserialize-obj)
  (test-serdes/deserialize-off)
  (test-serdes/deserialize-ply)
  (test-serdes/deserialize-stl))
