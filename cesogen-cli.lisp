;;;; cesogen-cli.lisp — Command-line interface for Cesogen
;;;;
;;;; SPDX-FileCopyrightText: Copyright (c) 2023, 2025 Paul A. Patience <paul@apatience.com>
;;;; SPDX-License-Identifier: MIT

;;;* Package definition

(uiop:define-package #:cesogen/cli
  (:use #:common-lisp #:cesogen)
  (:shadowing-import-from #:cesogen #:identity #:union #:intersection #:complement)
  (:import-from #:float-features)
  (:import-from #:clingon)
  (:import-from #:mgl-pax #:defsection #:section))
(in-package #:cesogen/cli)

;;;* Documentation

(defsection @cesogen-cli (:title "Cesogen command-line interface")
  ("cesogen/cli" asdf:system))

;;;* Implementation
;;;** Constants

(defconstant +exit-success+ 0)
(defconstant +exit-failure+ 1)

;;;** Commands

(defun top-level/options ()
  "Create and return the options for the top-level command."
  (list
   (clingon:make-option
    :boolean/true
    :description "print backtrace on error"
    :long-name "backtrace"
    :key :backtrace)
   (clingon:make-option
    :string
    :description "explicit bounds of SDF"
    :short-name #\b
    :parameter "BOUNDS"
    :key :bounds)
   (clingon:make-option
    :choice
    :description "contouring method"
    :short-name #\m
    :parameter "METHOD"
    :initial-value "tmc"
    :key :method
    :items '("tmc" "mt" "vtk-mc"))
   (clingon:make-option
    :filepath
    :description "path to output file"
    :short-name #\o
    :parameter "OUTPUT"
    :initial-value "out.ply" ; Default PLY because compact, common format
    :key :output-file)
   (clingon:make-option
    :string
    :description "samples to take of SDF"
    :short-name #\s
    :parameter "SAMPLES"
    :key :samples)
   (clingon:make-option
    :boolean/true
    :description "print diagnostic messages"
    :short-name #\v
    :key :verbose)))

(defun parse-bounds (cmd)
  (let ((string (clingon:getopt cmd :bounds)))
    (if (null string) nil (cesogen/fields::parse-vector string 6))))

(defun distribute-samples (samples bounds)
  (if (vectorp samples) samples
      (let* ((dx (- (aref bounds 3) (aref bounds 0)))
             (dy (- (aref bounds 4) (aref bounds 1)))
             (dz (- (aref bounds 5) (aref bounds 2)))
             (du (min dx dy dz))        ; minimal bound width
             (kx (/ dx du))
             (ky (/ dy du))
             (kz (/ dz du))
             (nu (if (null samples) 25
                     (expt (/ samples (* kx ky kz)) 1/3))))
        (vector (max 1 (round (* nu kx)))
                (max 1 (round (* nu ky)))
                (max 1 (round (* nu kz)))))))

(defun parse-samples (cmd)
  (let ((string (clingon:getopt cmd :samples)))
    (if (null string) nil
        (let ((samples (ignore-errors (cesogen/fields::parse-number* string))))
          (cond ((not (null samples))
                 (unless (plusp samples)
                   (format *error-output* "cesogen: samples ~S is nonpositive~%" string)
                   (clingon:exit +exit-failure+))
                 (unless (zerop (mod samples 1))
                   (format *error-output* "cesogen: samples ~S is noninteger~%" string)
                   (clingon:exit +exit-failure+)))
                (t
                 (setf samples (cesogen/fields::parse-vector string))
                 (when (find-if-not #'plusp samples)
                   (format *error-output* "cesogen: nonpositive samples in ~S~%" string)
                   (clingon:exit +exit-failure+))
                 (when (find-if-not (lambda (x) (zerop (mod x 1))) samples)
                   (format *error-output* "cesogen: noninteger samples in ~S~%" string)
                   (clingon:exit +exit-failure+))))
          samples))))

(defun format-bounds (stream bounds)
  (cond ((null stream)
         (with-output-to-string (stream)
           (format-bounds stream bounds)))
        (t
         (loop for first = t then nil for x across bounds do
           (unless first
             (write-char #\Space stream))
           (etypecase x
             (number (format stream "~,3E" (coerce x 'double-float)))
             ((eql :-infinity) (write-string "-inf" stream))
             ((eql :+infinity) (write-string "+inf" stream)))))))

(defun top-level/handler (cmd)
  "Perform the top-level command."
  (handler-bind ((error (lambda (e)
                          (cond ((clingon:getopt cmd :backtrace)
                                 (uiop:print-condition-backtrace e))
                                (t (format *error-output* "cesogen: ~A~%" e)))
                          (clingon:exit +exit-failure+))))
    (multiple-value-bind (sdf-form box list)
        (parse-sdf (clingon:command-arguments cmd) (parse-bounds cmd))
      (when (clingon:getopt cmd :verbose)
        (format *error-output* "cesogen: ")
        (labels ((recur (operation depth)
                   (unless (zerop depth)
                     (format *error-output* "         "))
                   (cond ((listp operation)
                          (destructuring-bind (operation . args) operation
                            (format *error-output* "~(~,,v@A~)~%" (* 2 depth) operation)
                            (loop for arg in args do
                              (recur arg (1+ depth)))))
                         (t
                          (format *error-output* "~(~,,v@A~)~%" (* 2 depth) operation)))))
          (recur list 0)))
      (unless (vectorp box)
        (labels ((unbound (bound)
                   (let ((value (cesogen/fields::bound-value bound)))
                     (cond ((cesogen/fields::+infinityp value) :+infinity)
                           ((cesogen/fields::-infinityp value) :-infinity)
                           (t value))))
                 (bounds-vector (bounds)
                   (vector (unbound (cesogen/fields::bounds-lx bounds))
                           (unbound (cesogen/fields::bounds-ly bounds))
                           (unbound (cesogen/fields::bounds-lz bounds))
                           (unbound (cesogen/fields::bounds-ux bounds))
                           (unbound (cesogen/fields::bounds-uy bounds))
                           (unbound (cesogen/fields::bounds-uz bounds)))))
          (setf box (bounds-vector box))))
      (let ((*read-default-float-format* 'double-float)
            (lower (subseq box 0 3))
            (upper (subseq box 3)))
        (flet ((lessp (a b)
                 (cond ((eq a :-infinity) t)
                       ((eq a :+infinity) nil)
                       ((eq b :-infinity) nil)
                       ((eq b :+infinity) t)
                       (t (< a b)))))
          (unless (every #'lessp lower upper)
            (format *error-output* "cesogen: grid bounds empty: ~A~%"
                    (format-bounds nil box))
            (clingon:exit +exit-failure+)))
        (when (some #'keywordp box)
          (setf box (map 'vector (lambda (x)
                                   (case x
                                     (:-infinity -1d0)
                                     (:+infinity 1d0)
                                     (t x)))
                         box)))
        ;; FIXME What if because of precision we get a wall
        ;; which results in a hole?
        ;; E.g., we could have the bounds, but we don't make
        ;; it all the way.
        ;; Actually, I close everything, so it might just
        ;; look flat in the end.
        (let ((grid (make-uniform-mesh box :dimensions (distribute-samples (parse-samples cmd) box))))
          (when (clingon:getopt cmd :verbose)
            (format *error-output* "cesogen: grid bounds: ~A~%"
                    (format-bounds nil (bounds grid)))
            (format *error-output* "cesogen: grid spacing: ~A~%"
                    (format-bounds nil (spacing grid)))
            (format *error-output* "cesogen: grid dimensions: ~{~A~^ ~}~%"
                    (coerce (dimensions grid) 'list)))
          (serialize (float-features:with-float-traps-masked (:overflow :invalid)
                       (contour grid
                                ;; SDF form can be an escaped function, so
                                ;; put the explicit (empty) local operations.
                                (eval `(cesogen/fields::sdf-lambda* (point) ()
                                         (declare #+sbcl (sb-ext:muffle-conditions sb-ext:compiler-note))
                                         ,sdf-form))
                                :method (intern (string-upcase
                                                 (clingon:getopt cmd :method))
                                                '#:keyword)))
                     (pathname (clingon:getopt cmd :output-file))))))))

(defun top-level/command ()
  "Create and return the top-level command."
  (clingon:make-command
   :name "cesogen"
   :description "cellular solid generator"
   :version "0.0"
   :usage "[-v] [-b BOUNDS] [-o FILE] [-s SAMPLES] SDF ..."
   :options (top-level/options)
   :handler #'top-level/handler))

;;;** Entry point

(defun words (string)
  "Split STRING into words."
  (let ((index 0)
        (length (length string))
        (buffer (make-string-output-stream)))
    (labels ((consume ()
               (if (< index length)
                   (prog1 (char string index)
                     (incf index))
                   nil))
             (whitespacep (char)
               (case char
                 (#.(remove-duplicates
                     '(#\Space #\Tab #\Return #\Linefeed #\Newline))
                  t)
                 (t nil)))
             (word ()
               (let ((word (get-output-stream-string buffer)))
                 (if (plusp (length word))
                     (list word)
                     nil))))
      (loop for char = (consume)
            when (null char)
              append (word)
              and do (loop-finish)
            if (whitespacep char)
              append (word)
            else
              do (case char
                   ((#\" #\')
                    (loop with quote = char
                          with start = (1- index)
                          for char = (consume)
                          when (null char)
                            do (error "Unclosed ~A quote in string from ~S."
                                      (ecase quote (#\" "double") (#\' "single"))
                                      (subseq string start))
                          until (eql char quote)
                          do (when (eql char #\\)
                               (setf char (consume))
                               (when (null char)
                                 (error "Trailing backslash in ~S."
                                        (if (> (length string) 32)
                                            (concatenate 'string (subseq string 0 32) "...")
                                            string))))
                             (write-char char buffer)))
                   (t
                    (when (eql char #\\)
                      (setf char (consume))
                      (when (null char)
                        (error "Trailing backslash in ~S."
                               (if (> (length string) 32)
                                   (concatenate 'string (subseq string 0 32) "...")
                                   string))))
                    (write-char char buffer)))))))

;;; Features of @file option (similar to gcc's):
;;; - file must exist
;;; - @@ for literal @
;;; - words separated by whitespace, specifically spaces, tabs, CR, LF
;;; - backslash escapes next character, including whitespace
;;; - single or double quotes to include whitespace
;;; - recursive
(defun expand-@file (args)
  "Expand `@file` options in ARGS."
  (labels ((recur (args inclusion-chain)
             (loop for arg in args
                   if (and (>= (length arg) 2)
                           (eql (char arg 0) #\@)
                           (not (eql (char arg 1) #\@)))
                     append (let ((file (subseq arg 1)))
                              (when (member file inclusion-chain :test #'equal)
                                (error "~@<@file inclusion recurs infinitely with chain ~S.~:@>"
                                       (reverse (cons file inclusion-chain))))
                              (recur (words (alexandria:read-file-into-string file))
                                     (cons file inclusion-chain)))
                   else
                     collect arg)))
    (recur args '())))

(declaim (ftype (function () nil) entry-point))
(defun entry-point ()
  (clingon:run (top-level/command)
               ;; TODO Avoid CLINGON.UTILS::ARGV?
               (expand-@file (clingon.utils::argv))))

;;;* Scratchpad

#+(or)
(progn
  (uiop:with-temporary-file (:stream stream1 :pathname pathname1)
    (write-string "a b c" stream1)
    :close-stream
    (uiop:with-temporary-file (:stream stream :pathname pathname)
      (format stream "this is --an 'hello there' set\\ of @/tmp/lala.opts @@lot")
      (uiop:with-output-file (stream2 #p"/tmp/lala.opts" :if-exists :supersede)
        (format stream2 "c d\\ e @~A" (namestring pathname)))
      :close-stream
      (expand-@file `("hello" ,(concatenate 'string "@" (namestring pathname)) "hoho" "--less")))))

;;; I'm not sure I like some of the style decisions of Clingon, but it's
;;; probably better to be consistent.
;;; The manual page will keep the standard style.
;;; I may change the Clingon style.
;;;
;;; I would prefer:
;;;
;;; - No angle brackets around placeholder variables
;;; - Sorting like in the manual page, i.e., not capital letters first
;;; - Better error messages when invalid options, etc.
;;;   Could just treat as string...
