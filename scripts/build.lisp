;;;; build.lisp — Build Cesogen CLI
;;;;
;;;; SPDX-FileCopyrightText: Copyright (c) 2023-2025 Paul A. Patience <paul@apatience.com>
;;;; SPDX-License-Identifier: MIT

;;; Usage:
;;;
;;;   sbcl --script scripts/build.lisp [--static|--gui]
;;;   ccl --no-init --load scripts/build.lisp
;;;   ecl --norc --shell scripts/build.lisp
;;;
;;; This script invokes ASDF:MAKE to build the CESOGEN/CLI system, or
;;; CESOGEN/CLI-STATIC if --static is provided, or CESOGEN/GUI if --gui
;;; is provided.
;;; If the CL_SOURCE_REGISTRY environment variable is unset, it
;;; initializes the source registry to the equivalent of
;;; 'CL_SOURCE_REGISTRY="$PWD//:"'.
;;;
;;; Dependencies: those of CESOGEN/CLI or CESOGEN/GUI for those systems,
;;; or for CESOGEN/CLI-STATIC, those of CESOGEN/CLI and asdf-release-ops
;;; and an SBCL built with :SB-LINKABLE-RUNTIME and
;;; :SB-PRELINK-LINKAGE-TABLE (see the asdf-release-ops project for a
;;; description of this).

(require "asdf")

#-(or ccl ecl sbcl)
(warn "Building with ~A is untested." (lisp-implementation-type))

#+sbcl
(defmethod asdf:perform ((o asdf:image-op) (c asdf:system))
  (uiop:dump-image (asdf:output-file o c) :executable t :compression
                   #+sb-core-compression t #-sb-core-compression nil))

#+ccl (setf *default-pathname-defaults* (uiop:getcwd))

(when (null (uiop:getenv "CL_SOURCE_REGISTRY"))
  (asdf:initialize-source-registry
   `(:source-registry (:tree ,*default-pathname-defaults*) :inherit-configuration)))

(let ((args (uiop:command-line-arguments)))
  (cond
    ((null args)
     (asdf:make "cesogen/cli"))
    ((equal args '("--static"))
     #+sbcl
     (progn
       (asdf:load-system "asdf-release-ops")
       (asdf:make "cesogen/cli-static"))
     #-sbcl
     (error "Building statically requires SBCL."))
    ((equal args '("--gui"))
     #+sbcl
     (asdf:make "cesogen/gui")
     #-sbcl
     (error "Building the GUI requires SBCL."))
    (t (format *error-output* "~
Usage: sbcl --script scripts/build.lisp [--static|--gui]
       ccl --no-init --load scripts/build.lisp
       ecl --norc --shell scripts/build.lisp~%")
       (uiop:quit 1))))
