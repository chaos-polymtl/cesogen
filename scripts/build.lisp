;;;; build.lisp — Build Cesogen CLI
;;;;
;;;; SPDX-FileCopyrightText: Copyright (c) 2023-2024 Paul A. Patience <paul@apatience.com>
;;;; SPDX-License-Identifier: MIT

;;; Usage:
;;;
;;;   sbcl --script scripts/build.lisp [--static|--gui]
;;;
;;; This script invokes ASDF:MAKE with cesogen/cli if no options are
;;; provided, or cesogen/cli-static if --static is provided, or
;;; cesogen/gui if --gui is provided.
;;;
;;; Dependencies: those of cesogen/cli or cesogen/gui for those systems,
;;; or those of cesogen/cli and asdf-release-ops and an SBCL built with
;;; :SB-LINKABLE-RUNTIME and :SB-PRELINK-LINKAGE-TABLE (see the
;;; asdf-release-ops project for a description of this) for
;;; cesogen/cli-static.

(require "asdf")

(defmethod asdf:perform ((o asdf:image-op) (c asdf:system))
  (uiop:dump-image (asdf:output-file o c) :executable t :compression
                   #+sb-core-compression t #-sb-core-compression nil))

(let ((args (uiop:command-line-arguments)))
  (cond ((null args) (asdf:make "cesogen/cli"))
        ((equal args '("--static"))
         (asdf:load-system "asdf-release-ops")
         (asdf:make "cesogen/cli-static"))
        ((equal args '("--gui"))
         (asdf:make "cesogen/gui"))
        (t (format *error-output* "Usage: sbcl --script scripts/build.lisp [--static|--gui]~%"))))
