;;;; passel-fetch.lisp — Fetch Common Lisp dependencies
;;;;
;;;; SPDX-FileCopyrightText: Copyright (c) 2023-2024 Paul A. Patience <paul@apatience.com>
;;;; SPDX-License-Identifier: MIT

;;;* Script preamble

;;; Assume ASDF is missing when running as a script.
#-asdf
(progn
  (pushnew :cesogen/scripts/passel-fetch-script *features*)
  (require "asdf"))

#+cesogen/scripts/passel-fetch-script
(progn
  #+ccl (setf *default-pathname-defaults* (uiop:getcwd))
  (when (null (uiop:getenv "CL_SOURCE_REGISTRY"))
    (asdf:initialize-source-registry
     `(:source-registry (:tree ,*default-pathname-defaults*) :inherit-configuration)))
  (asdf:load-systems "cesogen/scripts/passel" "cesogen/scripts/fanion"))

;;;* Package definition

(uiop:define-package #:cesogen/scripts/passel-fetch
  (:use #:common-lisp)
  ;; Avoid :LOCAL-NICKNAMES to support CL implementations with older ASDFs.
  (:import-from #:cesogen/scripts/passel)
  (:import-from #:cesogen/scripts/fanion))
(in-package #:cesogen/scripts/passel-fetch)

;;;* Documentation
;;;
;;; This script is a thin layer over the part of Passel which fetches
;;; Common Lisp dependencies.
;;; Its dependencies must be similarly bare.

;;;* Implementation
;;;** Helpers

;;; If file starts with qlfile, it is detected as qlfile, similarly to
;;; Makefile conventions, like Makefile.a, Makefile.b, and
;;; Containerfiles too.
(defun pathname-parse-client (pathname)
  (cond ((equal (pathname-name pathname) "qlfile")
         (make-instance 'cesogen/scripts/passel:qlfile-client))
        (t (error "~@<Cannot detect format from filename ~S.~:@>"
                  (file-namestring pathname)))))

;;; TODO: Provide a starred version which mimics exactly the CLI.
;;; And a non-starred version which is more simple.
;;; That would be good for cksum I think.
;;;
;;; For example, here there could be a function which reads a config and
;;; downloads.
;;; Then the wrapper which sets the programs and based on the format.
;;; One being intended for interactive use, i.e., without aliases.
;;;
;;; Yes, that is a great idea.
;;; OH YES AND ALSO: that way, I can have the CLI wrapper take a verbose
;;; option, which the single function one doesn't need.
;;; And so the individual one is more pure.
;;; Some situations might require polluting the single-functions with
;;; :verbose, though.
;;;
;;; parse-client or format?
;;; Format is nice, but parse-client allows users to provide their own formats.
;;;
;;; REVIEW output-directory keyword vs mandatory.
;;; Makes sense to have default, since cli is default.
;;; But for the generic functions, should it be required?
;;; Accept NIL output-directory to conform to NIL outputs for other CLI wrappers
;;; which mean no output.
;;;
;;;
;;; Hmm, mandatory also suggests that maybe the directory doesn't exist.
;;; Here I can make the directory.
;;; Since it should be like the CLI command.
;;; Safer for now to not mkdir in the generic functions.
;;;
;;; TODO: Better way than TRANSFORM to print diagnostics, but without
;;; introducing diagnostics logic into PASSEL:FETCH.

;;; The SYNCHRONIZE argument is not called SUPERSEDE because
;;; ENSURE-DEPENDENCIES could eventually invoke a possible PASSEL:UPDATE
;;; function, thus allowing IF-EXISTS to be limited to PASSEL:FETCH.
(defun ensure-dependencies (input &key parse-client
                                    (output-directory *default-pathname-defaults*)
                                    (transform #'identity)
                                    synchronize)
  (loop with parse-client
          = (or parse-client
                ;; Cannot check for CL:FILE-STREAM type because
                ;; CL:*STANDARD-OUTPUT* may be an unnamed one.
                (cond ((null (ignore-errors (pathname input)))
                       (error "~@<Cannot detect format from unnamed stream.~:@>"))
                      (t (pathname-parse-client input))))
        for source in (cesogen/scripts/passel:parse parse-client input)
        initially (ensure-directories-exist output-directory)
        do (cesogen/scripts/passel:fetch (funcall transform source) output-directory
                                         :if-exists (if synchronize :supersede nil))))

(defun ensure-dependencies* (input-or-inputs &key parse-client
                                               (output-directory *default-pathname-defaults*)
                                               synchronize program-aliases verbose)
  (flet ((program-alias (symbol)
           (cond ((null program-aliases) (symbol-value symbol))
                 (t (gethash symbol program-aliases (symbol-value symbol))))))
    (declare (inline program-alias))
    (let ((cesogen/scripts/passel:*curl-program*
            (program-alias 'cesogen/scripts/passel:*curl-program*))
          (cesogen/scripts/passel:*tar-program*
            (program-alias 'cesogen/scripts/passel:*tar-program*))
          (cesogen/scripts/passel:*unzip-program*
            (program-alias 'cesogen/scripts/passel:*unzip-program*))
          (cesogen/scripts/passel:*git-program*
            (program-alias 'cesogen/scripts/passel:*git-program*)))
      (loop for input in (if (listp input-or-inputs) input-or-inputs
                             (list input-or-inputs))
            do (ensure-dependencies
                input
                :parse-client parse-client
                :output-directory output-directory
                ;; Could check the direxistsp ourselves.
                ;; Or it would be better to have a handler-bind I guess.
                :transform (if verbose
                               (lambda (source)
                                 (let ((name (cesogen/scripts/passel:name source)))
                                   (cond
                                     ((and (not synchronize)
                                           (uiop:directory-exists-p
                                            (uiop:merge-pathnames* name output-directory)))
                                      (format *error-output*
                                              "passel-fetch: already fetched ~A~%" name))
                                     (t (format *error-output*
                                                "passel-fetch: fetching ~A~%" name))))
                                 source)
                               #'identity)
                :synchronize synchronize)))))

;;;** Entrypoint
;;;
;;; When Passel gets support for program types, e.g., copier for rsync
;;; and robocopy, -p can be made to accept copier=rsync=myrsync.

(defparameter +usage+
  "Usage: sbcl --script scripts/passel-fetch.lisp
            [-sv] [-f FORMAT] [-o DIRECTORY] [-p ALIASES]* [--backtrace]
            [FILE ...]")

(defparameter +help+
  "Fetch Common Lisp dependencies.

Usage:
  sbcl --script scripts/passel-fetch.lisp
       [-sv] [-f FORMAT] [-o DIRECTORY] [-p ALIASES]* [--backtrace] [FILE ...]
  sbcl --script scripts/passel-fetch.lisp --help

Options:
  --backtrace   Print backtrace on error.
  -f FORMAT     Input format (only \"qlfile\" for now, default from filename).
  --help        Print this help message and exit.
  -o DIRECTORY  Output directory (default current directory).
  -p ALIASES    Program aliases: \"PROGRAM=ALIAS[,...]\".
                Known programs: \"curl\", \"tar\", \"unzip\", \"git\".
  -s            Synchronize dependencies (for now refetches them).
  -v            Print diagnostic messages.

Arguments:
  FILE          Read dependencies from FILE instead of stdin unless \"-\".")

(defun parse-format (string)
  (cond ((equal string "qlfile")
         (make-instance 'cesogen/scripts/passel:qlfile-client))
        (t (error "~@<Format ~S is unrecognized.~:@>" string))))

(defun parse-output-directory (string)
  (uiop:ensure-directory-pathname (uiop:parse-native-namestring string)))

(defun parse-program-aliases (string)
  (loop with table = (make-hash-table :size 4)
        for assignment in (uiop:split-string string :separator '(#\,))
        for (program alias) = (uiop:split-string assignment :max 2 :separator '(#\=))
        collect (cond ((equal program "curl")
                  (setf (gethash 'cesogen/scripts/passel:*curl-program* table) alias))
                 ((equal program "tar")
                  (setf (gethash 'cesogen/scripts/passel:*tar-program* table) alias))
                 ((equal program "unzip")
                  (setf (gethash 'cesogen/scripts/passel:*unzip-program* table) alias))
                 ((equal program "git")
                  (setf (gethash 'cesogen/scripts/passel:*git-program* table) alias))
                 (t (error "~@<Program ~S is unrecognized.~:@>" program)))
        finally (return table)))

(defun combine-program-aliases (table1 table2)
  (loop with new-table = (make-hash-table :size 4)
        for table in (list table1 table2)
        do (loop for program-var being the hash-keys of table using (hash-value alias)
                 do (setf (gethash program-var new-table) (gethash program-var table)))
        finally (return new-table)))

(defun parse-input (string)
  (if (equal "-" string) uiop:*stdin*
      (uiop:parse-native-namestring string)))

(defparameter +options+
  (list
   (cesogen/scripts/fanion:make-option 'backtrace nil "backtrace")
   (cesogen/scripts/fanion:make-option 'parse-client #\f nil
                                       :value #'parse-format)
   (cesogen/scripts/fanion:make-option 'help nil "help")
   (cesogen/scripts/fanion:make-option 'output-directory #\o nil
                                       :value #'parse-output-directory)
   (cesogen/scripts/fanion:make-option 'program-aliases #\p nil
                                       :initial-value (make-hash-table :size 0)
                                       :value #'parse-program-aliases
                                       :reduce #'combine-program-aliases)
   (cesogen/scripts/fanion:make-option 'synchronize #\s nil)
   (cesogen/scripts/fanion:make-option 'verbose #\v nil)))

(defun main ()
  (let* ((options (handler-case
                      (multiple-value-bind (options arguments)
                          (cesogen/scripts/fanion:parse
                           +options+ (uiop:command-line-arguments))
                        (when (gethash 'help options)
                          (ignore-errors
                           (write-string +help+ uiop:*stdout*)
                           (terpri uiop:*stdout*))
                          (uiop:quit 0))
                        (setf (gethash 'inputs options)
                              (if (endp arguments)
                                  (list uiop:*stdin*)
                                  (mapcar #'parse-input arguments)))
                        options)
                    (error (e)
                      (uiop:with-safe-io-syntax ()
                        (ignore-errors
                         (format uiop:*stderr* "passel-fetch: ~A~%" e)
                         (write-string +usage+ uiop:*stderr*)
                         (terpri uiop:*stderr*)))
                      (uiop:quit 1))))
         (backtrace (gethash 'backtrace options)))
    (handler-bind ((error (lambda (e)
                            (uiop:with-safe-io-syntax ()
                              (ignore-errors
                               (cond (backtrace (uiop:print-condition-backtrace e))
                                     (t (format uiop:*stderr* "passel-fetch: ~A~%" e)))))
                            (uiop:quit 1))))
      (ensure-dependencies* (gethash 'inputs options)
                            :parse-client (gethash 'parse-client options)
                            :output-directory (gethash 'output-directory options)
                            :synchronize (gethash 'synchronize options)
                            :program-aliases (gethash 'program-aliases options)
                            :verbose (gethash 'verbose options))))
  (uiop:quit 0))

#+cesogen/scripts/passel-fetch-script (main)
