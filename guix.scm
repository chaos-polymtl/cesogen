;;; SPDX-FileCopyrightText: Copyright (c) 2023-2025 Paul A. Patience <paul@apatience.com>
;;; SPDX-License-Identifier: MIT

;; Usage:
;;
;;   guix build -f guix.scm   # Build the package
;;   guix package -f guix.scm # Install the package

(define-module (cesogen-package)
  #:use-module (guix build-system asdf)
  #:use-module (guix gexp)
  #:use-module ((guix licenses) #:prefix license:)
  #:use-module (guix packages)
  #:use-module (gnu packages graphics)
  #:use-module (gnu packages lisp-check)
  #:use-module (gnu packages lisp-xyz)
  #:use-module (gnu packages maths)
  #:use-module (gnu packages python)
  #:use-module (gnu packages python-science)
  #:use-module (gnu packages python-xyz)
  #:use-module (gnu packages simulation))

(define-public sbcl-cesogen
  (let* ((source-dir (dirname (current-filename))))
    (package
      (name "sbcl-cesogen")
      (version "0.1.0")
      (source (local-file source-dir #:recursive? #t
                          #:select?
                          (lambda (file stat)
                            (or (eq? 'directory (stat:type stat))
                                (regexp-exec (make-regexp "\\.asd$|\\.lisp$")
                                             file)))))
      (build-system asdf-build-system/sbcl)
      ;; Don't know how to specify sbcl-cesogen:bin with guix package -f.
      ;;(outputs '("out" "bin"))
      (arguments
       (list #:phases
             #~(modify-phases %standard-phases
                 (add-after 'unpack 'fix-paths
                   (lambda _
                     (substitute* '("contour.lisp"
                                    "proximity.lisp"
                                    "contrib/meshio.lisp")
                       (("\"python\"")
                        (string-append "\"" (which "python") "\"")))))
                 (add-after 'create-asdf-configuration 'build-program
                   (lambda* (#:key outputs #:allow-other-keys)
                     (build-program
                      ;; Change to "bin" later.
                      (string-append (assoc-ref outputs "out") "/bin/cesogen")
                      outputs
                      #:dependencies '("cesogen/cli")
                      #:entry-program '((cesogen/cli::entry-point))
                      #:compress? #t))))))
      (native-inputs
       (list sbcl-flexi-streams
             sbcl-trivial-octet-streams
             sbcl-try))
      (inputs
       (list python-wrapper
             python-pyvista
             sbcl-alexandria
             sbcl-clingon
             sbcl-float-features
             sbcl-introspect-environment
             sbcl-mgl-pax
             sbcl-nibbles
             sbcl-numpy-file-format
             sbcl-pathname-utils))
      (home-page "https://git.sr.ht/~paulapatience/cl-cesogen")
      (synopsis "Cellular solid generator for Common Lisp")
      (description
       "Cesogen is a Common Lisp library and command-line interface for
generating cellular solids.")
      (license license:expat))))

sbcl-cesogen
