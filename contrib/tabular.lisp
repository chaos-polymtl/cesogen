;;;; tabular.lisp — Utilities for tabular data
;;;;
;;;; SPDX-FileCopyrightText: Copyright (c) 2023 Paul A. Patience <paul@apatience.com>
;;;; SPDX-License-Identifier: MIT

;;;* Package definition

(uiop:define-package #:cesogen/contrib/tabular
  (:documentation "Utilities for tabular data.
See @CESOGEN-CONTRIB-TABULAR.")
  (:use #:common-lisp)
  (:local-nicknames (#:a #:alexandria))
  (:import-from #:mgl-pax #:defsection))
(in-package #:cesogen/contrib/tabular)

;;;* Documentation
;;;
;;; Oft-used sources of inspiration for this package's API are Polars [1]
;;; and Pandas [2].
;;;
;;; Some design considerations and rationales:
;;;
;;; Polars and Pandas do not pad columns with mismatched lengths, though
;;; Pandas pads rows.
;;; Pandas replicates numbers, but Polars does not.
;;; This package does not pad or replicate, though replicating may be
;;; added later.
;;;
;;; Polars can detect the input format, i.e., columns or rows provided,
;;; but defaults to columns; Pandas too, but it defaults to rows.
;;; Eventually this package could detect the input format, but for now it
;;; expects all columns.
;;;
;;; Polars and Pandas can serialize to JSON in several different ways.
;;; Keep them in mind when adding JSON-CLIENT.
;;;
;;; [1]: https://pola-rs.github.io/polars/py-polars/html/reference/index.html
;;; [2]: https://pandas.pydata.org/pandas-docs/stable/reference/index.html

(defsection @cesogen-contrib-tabular (:title "Utilities for tabular data")
  (serialize generic-function)
  (dsv-client class)
  (serialize (method () (dsv-client sequence stream)))
  (serialize (method () (dsv-client hash-table stream))))

;;;* Implementation
;;;** Helpers

(declaim (inline ensure-vector))
(defun ensure-vector (sequence)
  "Return SEQUENCE as a vector, converting it if necessary."
  (if (vectorp sequence) sequence (coerce sequence 'vector)))

(declaim (inline ensure-string))
(defun ensure-string (sequence)
  "Return SEQUENCE as a string, converting it if necessary."
  (if (stringp sequence) sequence (coerce sequence 'string)))

(defun sequence-columns (sequence)
  "Return the indices of SEQUENCE as a vector."
  (let ((columns (make-array (length sequence))))
    (loop for i below (length columns)
          do (setf (aref columns i) i))
    columns))

(defun hash-table-columns (table)
  "Return the keys of TABLE as a vector."
  (let ((columns (make-array (hash-table-count table))))
    (loop for i below (length columns)
          for column being the hash-keys in table
          do (setf (aref columns i) column))
    columns))

;;;** Generic functions

;;; To allow serialization to be eventually optimized, SERIALIZE-VALUE is
;;; not provided.
(defgeneric serialize (client data destination &key &allow-other-keys)
  (:documentation "Serialize DATA to DESTINATION according to CLIENT."))

;;; The eventual DESERIALIZE function will return the column names as a
;;; second value, like Julia's readdlm [1] returns them as the second of
;;; a tuple, because the data types handled by this package's default
;;; methods are meant to be built-in CL data types.
;;;
;;; [1]: https://docs.julialang.org/en/v1/stdlib/DelimitedFiles/

;;;** DSV
;;;
;;; The DSV format is described in the Art of Unix Programming [1].
;;;
;;; [1]: http://www.catb.org/esr/writings/taoup/html/ch05s02.html

;;; TODO: Add support for multidimensional arrays.
;;; TODO: Probably add FLOAT-PRECISION argument.
;;; TODO: Maybe allow alists and plists like shasht [1] does, e.g., with
;;; variables *PRINT-ALIST-AS-HASH-TABLE*, *PRINT-HASH-TABLE-ALIST-TAGS*,
;;; etc.

(defclass dsv-client () ()
  (:documentation "Client class for DSV serialization.
DSV stands for delimiter-separated values and is essentially the
TSV (tab-separated values) format but with a configurable separator."))

(declaim (ftype (function (simple-vector stream simple-vector string string)
                          (values null &optional))
                serialize-dsv))
(declaim (inline serialize-dsv))
(defun serialize-dsv (data stream header column-separator row-separator)
  (when (plusp (length data))
    (with-standard-io-syntax
      (let ((*print-readably* nil)
            (*read-default-float-format* 'double-float))
        (when (plusp (length header))
          (write-string (string (aref header 0)) stream)
          (loop for c from 1 below (length header)
                do (write-string column-separator stream)
                   (write-string (string (aref header c)) stream))
          (write-string row-separator stream))
        (loop for r below (length (aref data 0)) do
          (princ (aref (aref data 0) r) stream)
          (loop for c from 1 below (length data)
                do (write-string column-separator stream)
                   (princ (aref (aref data c) r) stream))
          (write-string row-separator stream))))))

;;; SERIALIZE specialized to CL:SEQUENCEs takes a COLUMNS argument to be
;;; consistent with the specialization to CL:HASH-TABLEs, and also
;;; because in the future, the support for sequences may be extended to
;;; association lists and property lists, where choosing named columns
;;; could be useful.
;;; In dataframe libraries, this argument should not be necessary,
;;; because selecting a subset of columns would be accomplished by a
;;; select operation, like in Polars or Vellum [1].
;;; But the default methods of this package are designed to handle
;;; built-in CL data types without ceremony, so functions for
;;; transforming sequences and hash tables are out of scope.
;;; Incidentally, Pandas does allows choosing the columns when
;;; serializing in some formats, unlike Polars; it seems more awkward to
;;; choose columns in Pandas.
;;;
;;; The `column_i` default naming scheme was chosen to be like Polars'.
;;;
;;; [1]: https://github.com/sirherrbatka/vellum
(defmethod serialize ((client dsv-client) (sequence sequence) (stream stream)
                      &key (columns nil columns-p) (header t)
                        (column-separator (string #\Tab))
                        (row-separator (string #\Newline)))
  "Serialize the SEQUENCE of columns to STREAM in DSV format.
If COLUMNS is provided, write only those columns whose indices it
contains.
If HEADER is nonempty, write the header with the names contained
therein; if it is T, the columns are named `column_i` where `i` is the
column index.

The columns are written separated by COLUMN-SEPARATOR and the rows by
ROW-SEPARATOR.

Header names must be string designators, and separators must be
sequences of characters.
Values are currently printed via CL:PRINC, so they should be numbers or
string designators."
  (let* ((vector (ensure-vector sequence))
         (columns (if columns-p (ensure-vector columns) (sequence-columns vector)))
         (data (make-array (length columns))))
    (loop for i below (length data) do
      (let ((column (aref columns i)))
        (unless (and (integerp column) (< -1 column (length vector)))
          (error "~@<Column ~A does not exist.~:@>" column))
        (setf (aref data i) (ensure-vector (aref vector column)))))
    (unless (loop for c from 1 below (length data)
                  always (eql (length (aref data 0)) (length (aref data c))))
      (error "~@<Column lengths ~S are not all equal.~:@>" (map 'list #'length data)))
    (serialize-dsv data stream
                   (cond ((null header) #())
                         ((eq header t)
                          (map 'vector
                               (lambda (column)
                                 (concatenate 'string "column_" (princ-to-string column)))
                               columns))
                         (t (let ((h (ensure-vector header)))
                              (unless (eql (length h) (length columns))
                                (error "~@<Header names are ~A but columns are ~A.~:@>"
                                       (length h) (length columns)))
                              h)))
                   (ensure-string column-separator)
                   (ensure-string row-separator))))

(defmethod serialize ((client dsv-client) (table hash-table) (stream stream)
                      &key (columns nil columns-p) (header t)
                        (column-separator (string #\Tab))
                        (row-separator (string #\Newline)))
  "Serialize the TABLE of columns to STREAM in DSV format.
If COLUMNS is provided, write only those columns whose keys it contains.
If HEADER is nonempty, write the header with the names contained
therein; if it is T, the columns are named after the table keys.

The columns are written separated by COLUMN-SEPARATOR and the rows by
ROW-SEPARATOR.

Header names must be string designators, and separators must be
sequences of characters.
Values are currently printed via CL:PRINC, so they should be numbers or
string designators."
  (let* ((columns (if columns-p (ensure-vector columns) (hash-table-columns table)))
         (data (make-array (length columns))))
    (loop for i below (length data) do
      (let ((column (aref columns i)))
        (multiple-value-bind (value present-p) (gethash column table)
          (unless present-p
            (error "~@<Column ~S does not exist.~:@>" column))
          (setf (aref data i) (ensure-vector value)))))
    (unless (loop for c from 1 below (length data)
                  always (eql (length (aref data 0)) (length (aref data c))))
      (error "~@<Column lengths ~S are not all equal.~:@>" (map 'list #'length data)))
    (serialize-dsv data stream
                   (cond ((null header) #())
                         ((eq header t) columns)
                         (t (let ((h (ensure-vector header)))
                              (unless (eql (length h) (length columns))
                                (error "~@<Header names are ~A but columns are ~A.~:@>"
                                       (length h) (length columns)))
                              h)))
                   (ensure-string column-separator)
                   (ensure-string row-separator))))
