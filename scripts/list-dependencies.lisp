;;;; list-dependencies.lisp — List Common Lisp dependencies via Guix
;;;;
;;;; SPDX-FileCopyrightText: Copyright (c) 2023 Paul A. Patience <paul@apatience.com>
;;;; SPDX-License-Identifier: MIT

;;;* Package definition

;;; FIXME Nothing is done.

(uiop:define-package #:cesogen/scripts/list-dependencies
  (:use #:common-lisp)
  (:import-from #:clingon)
  (:import-from #:ospm)
  (:import-from #:mgl-pax #:defsection))
(in-package #:cesogen/scripts/list-dependencies)

;;;* Documentation

(defsection @list-dependencies (:title "List Common Lisp dependencies via Guix")
  (list-dependencies function))

;;;* Implementation

;;;** Commands

(defun list-dependencies (name &key verbose)
  (let* ((ospm:*manager* (make-instance 'ospm:guix-manager))
         (dependencies (make-hash-table :test 'equal)))
    (labels ((recur (name)
               (when (uiop:string-prefix-p "sbcl-" name)
                 (let* ((packages (ospm:find-os-packages name))
                        (package (first packages)))
                   (unless (null (rest packages))
                     (format *error-output*
                             "list-dependencies: taking first of versions ~S~%" packages))
                   (when (null (gethash name dependencies))
                     (when verbose
                       (format *error-output* "list-dependencies: processing ~S~%" name))
                     (setf (gethash name dependencies) package)
                     (map nil #'recur (ospm:native-inputs package))
                     (map nil #'recur (ospm:inputs package))
                     (map nil #'recur (ospm:propagated-inputs package)))))))
      (recur name))
    (sort (loop for package being the hash-values in dependencies
                collect package)
          #'string< :key #'ospm:name)))

;;; OSPM::GUIX-EVAL fails for some reason (see further below), so define
;;; our own (slower) version.
(defun guix-eval (&rest forms)
  (uiop:with-temporary-file (:stream stream :pathname pathname)
    (let ((*package* (find-package '#:cesogen/scripts/list-dependencies))
          (*print-case* :downcase))
      (loop for form in forms do
        (prin1 form stream)
        (terpri stream)))
    :close-stream
    (uiop:run-program (list "guix" "repl" (namestring pathname))
                      :output :string :error-output *error-output*)))

;;; This fails.
#+(or)
(ospm::guix-eval
 '(use modules (gnu packages))
 '(specification->package "sbcl-ospm"))

(defun package-url (name)
  (handler-bind ((warning (lambda (c)
                            (format *error-output* "list-dependencies: ~A" c)
                            (muffle-warning))))
    (let ((url (handler-case
                   (guix-eval
                    '(use-modules (gnu packages) (guix packages))
                    `(display
                      (origin-uri
                       (package-source
                        (specification->package ,name)))))
                 (error () nil))))
      (cond ((or (uiop:string-prefix-p "http:" url)
                 (uiop:string-prefix-p "https:" url))
             url)
            (t
             (warn "Skipping unrecognized URL ~S." url)
             nil)))))

(defun print-dependencies (dependencies)
  (loop for package in dependencies do
    (let ((source (ospm:source package))
          (name (ospm:name package)))
      (cond (source
             (format t "git ~A ~A :ref ~A~%"
                     name
                     (when source (ospm::url source))
                     (when source (ospm::commit source))))
            (t
             (format t "http ~A ~A~%"
                     name
                     (package-url name)))))))

#|
((and (>= (string-length commit) 7)
         (string-every (lambda (c) (char-set-contains? char-set:hex-digit
 c))
                       commit))
    'ref)
   ((string-match "[0-9]+[^A-Za-z][0-9]+" commit) 'tag)
   (else 'branch)))
;;; >=
|#

(defvar *deps* (list-dependencies "sbcl-ospm"))

(defun top-level/options ()
  "Create and return the options for the top-level command."
  (list
   (clingon:make-option
    :boolean/true
    :description "print backtrace on error"
    :long-name "backtrace"
    :key :backtrace)
   (clingon:make-option
    :filepath
    :description "path to output file"
    :short-name #\o
    :parameter "OUTPUT"
    :key :output-file)
   (clingon:make-option
    :boolean/true
    :description "print diagnostic messages"
    :short-name #\v
    :key :verbose)))

(defun top-level/handler (cmd)
  "Perform the top-level command."
  (handler-bind ((error (lambda (e)
                          (cond ((clingon:getopt cmd :backtrace)
                                 (uiop:print-condition-backtrace e))
                                (t (format *error-output* "list-dependencies: ~A~%" e)))
                          (clingon:exit 1))))
    (loop for name in (clingon:command-arguments cmd) do
      (let ((deps (list-dependencies name)))
        (print-dependencies deps)))))

(defun top-level/command ()
  "Create and return the top-level command."
  (clingon:make-command
   :name "list-dependencies"
   :description "list Common Lisp dependencies"
   :version "0.1.0"
   :usage "[-v] [--backtrace] [-o <OUTPUT>] <PACKAGE> ..."
   :options (top-level/options)
   :handler #'top-level/handler))

;;;** Entry point

(declaim (ftype (function () nil) entry-point))
(defun entry-point ()
  (clingon:run (top-level/command)))
