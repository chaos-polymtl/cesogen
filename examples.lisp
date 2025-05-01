;;;; examples.lisp — Example datasets
;;;;
;;;; SPDX-FileCopyrightText: Copyright (c) 2023 Paul A. Patience <paul@apatience.com>
;;;; SPDX-License-Identifier: MIT

;;;* Package definition

(uiop:define-package #:cesogen/examples
  (:documentation "Example datasets.
See @CESOGEN-EXAMPLES.")
  (:use #:common-lisp)
  (:local-nicknames (#:mesh #:cesogen/mesh)
                    (#:contour #:cesogen/contour)
                    (#:f #:cesogen/fields)
                    (#:proximity #:cesogen/proximity)
                    (#:serdes #:cesogen/serdes))
  (:import-from #:cesogen/tpms)
  (:import-from #:dexador)
  (:import-from #:chipz)
  (:import-from #:mgl-pax #:defsection))
(in-package #:cesogen/examples)

;;;* Documentation

(defsection @cesogen-examples (:title "Example datasets")
  "This package provides ways to load built-in and download external
example datasets.
It is not reexported from the CESOGEN package because it has several
additional dependencies.

The external datasets are taken from various sources, including the
[PyVista example data repository](https://github.com/pyvista/vtk-data/),
the [Stanford 3D Scanning Repository](http://graphics.stanford.edu/data/3Dscanrep/)
and the [OpenGP repository](https://github.com/OpenGP/OpenGP).
The specific source of each dataset is indicated in the corresponding
function's docstring.
Consult it for usage and licensing information of the dataset.

This package makes no guarantees on the availability of the external
datasets.
The downloads may fail at any time and for any reason.

The API of this package is inspired by
[PyVista's examples module](https://docs.pyvista.org/version/stable/api/examples/index.html).
Indeed, this package even sources some datasets from the same place."
  (@examples-built-in section)
  (@examples-external section))

;;;* Implementation
;;;** Built-in examples
;;;
;;; The terms for the kinds of TPMS-like lattice structures are taken
;;; from the equation-based lattice structure dataset [1], except for
;;; TPSf, which would result in a keyword like :SURFACE, but the lattice
;;; structures are already surfaces.
;;; So, use :SHELL.
;;;
;;; [1]: https://github.com/jwf23/Equation-Based-Lattice-Structure-Dataset

(defsection @examples-built-in (:title "Built-in examples")
  "The built-in examples are actually generated on the fly by Cesogen.
They consist of common TPMSs."
  (gyroid function)
  (d-surface function)
  (p-surface function)
  (iwp-surface function)
  (neovius function)
  (lidinoid function)
  (gyroid-function function)
  (d-surface-function function)
  (p-surface-function function)
  (iwp-surface-function function)
  (neovius-function function)
  (lidinoid-function function)
  (*default-grid* variable))

(defvar *default-grid*
  (mesh:make-uniform-mesh #(-1 -1 -1 1 1 1) :spacing #(0.075d0 0.075d0 0.075d0))
  "The default grid used to contour the built-in examples.
Some examples may require a finer grid.
This default is suitable for endoskeleton, exoskeleton and shell gyroids
with otherwise default parameters.")

(macrolet ((define-tpms-example (name function-name description)
             `(progn
                (declaim (ftype (function (&key (:kind (member :endoskeleton
                                                               :exoskeleton
                                                               :shell))
                                                (:scale vector)
                                                (:isovalue number)
                                                (:eccentricity number))
                                          (values function &optional))
                                ,function-name))
                (defun ,function-name (&key (kind :endoskeleton)
                                         (scale #(1d0 1d0 1d0))
                                         (isovalue (if (eq kind :shell) 0.5d0 0d0))
                                         (eccentricity 0d0))
                  ,(format nil "Return ~A function." description)
                  ,(let ((function (uiop:find-symbol* name '#:cesogen/tpms)))
                     `(ecase kind
                        (:endoskeleton
                         (f::sdf-lambda* (point)
                           (f:scale (f:offset (,function) isovalue)
                                    scale)))
                        (:exoskeleton
                         (f::sdf-lambda* (point)
                           (f:scale (f:complement
                                     (f:offset (,function) isovalue))
                                    scale)))
                        (:shell
                         (f::sdf-lambda* (point)
                           (f:scale (f:shell (f:offset (,function) eccentricity)
                                             (() (* 2 isovalue)))
                                    scale))))))

                (declaim (ftype (function (&key (:kind (member :endoskeleton
                                                               :exoskeleton
                                                               :shell))
                                                (:scale vector)
                                                (:isovalue number)
                                                (:eccentricity number)
                                                (:grid mesh:uniform-mesh))
                                          (values mesh:triangle-mesh &optional))
                                ,name))
                (defun ,name (&key (kind :endoskeleton)
                                (scale #(1d0 1d0 1d0))
                                (isovalue (if (eq kind :shell) 0.5d0 0d0))
                                (eccentricity 0d0)
                                (grid *default-grid*))
                  ,(format nil "Return ~A mesh." description)
                  (contour:contour grid (,function-name :kind kind
                                                        :scale scale
                                                        :isovalue isovalue
                                                        :eccentricity eccentricity))))))
  (define-tpms-example gyroid gyroid-function "a gyroid")
  (define-tpms-example d-surface d-surface-function "a D surface")
  (define-tpms-example p-surface p-surface-function "a P surface")
  (define-tpms-example iwp-surface iwp-surface-function "an IWP surface")
  (define-tpms-example neovius neovius-function "Neovius's surface")
  (define-tpms-example lidinoid lidinoid-function "a lidinoid"))

;;;** External examples
;;;
;;; Pooch [1], which PyVista uses to download its examples, verifies
;;; checksums and also somehow detects when it should redownload data
;;; files.
;;; TODO: Maybe figure out when data files should be redownloaded.
;;;
;;; [1]: https://github.com/fatiando/pooch

(defsection @examples-external (:title "External examples")
  (armadillo function)
  (bunny function)
  (horse function)
  (spider function)
  (armadillo-function function)
  (bunny-function function)
  (horse-function function)
  (spider-function function)
  (download-armadillo function)
  (download-bunny function)
  (download-horse function)
  (download-spider function)
  (download-all function)
  (download-file function)
  (*cache-directory* variable)
  (default-cache-directory function))

;;; This follows the recommendations of directories-rs except for macOS,
;;; because [1] recommends using the XDG directories for command-line
;;; tools on macOS.
;;; But then should not something similar be done for Windows?
;;; TODO: Decide on good Windows/macOS default for project cache
;;; directory.
;;;
;;; [1]: https://stackoverflow.com/questions/3373948/equivalents-of-xdg-config-home-and-xdg-data-home-on-mac-os-x/5084892#comment67156521_3373948
(defun default-cache-directory ()
  "Return the default cache directory for the CESOGEN/EXAMPLES package.
According to the terminology of
[directories-rs](https://github.com/dirs-dev/directories-rs), this is a
project cache directory."
  (uiop:os-cond
   ((uiop:os-unix-p) (uiop:xdg-cache-home "cesogen/"))
   ((uiop:os-windows-p)
    (let ((dir (uiop:get-folder-path :local-appdata)))
      (when (null dir)
        (error "~@<%LocalAppData% is not set.~:@>"))
      (uiop:subpathname dir "Cesogen/cache/")))
   (t (uiop:xdg-cache-home "cesogen/"))))

;;; UIOP initializees UIOP:*TEMPORARY-DIRECTORY* to NIL and has the
;;; UIOP:TEMPORARY-DIRECTORY function check if it is NIL.
;;; Not sure why, so here *CACHE-DIRECTORY* is set immediately.
(defvar *cache-directory* (default-cache-directory)
  "The project cache directory for CESOGEN/EXAMPLES.")

;;; FIXME HERE below
;;; FIXME Need to check character vs (unsigned-byte 8).
;;; Need to maybe use copy-stream.
;;; Need to figure out how to leave the existing one and what argument to use.
;;; :if-does-not-exist :download or :if-exists or something.
(defun download-file (url out-file &key (if-exists :error)
                                     (element-type uiop:*default-stream-element-type*)
                                     (output-directory *cache-directory*))
  (ecase if-exists
    ((nil)
     (when (uiop:file-exists-p out-file)
       (return-from download-file)))
    (:error
     (when (uiop:file-exists-p out-file)
       (error "~@<~S already exists.~:@>" out-file)))
    (:supersede))
  (let ((decompression-format
          (let ((ext (string-downcase (pathname-type url))))
            (cond ((equal ext "bz2") 'chipz:bzip2)
                  ((equal ext "gz") 'chipz:gzip)
                  (t nil)))))
    (cond
      ((null decompression-format)
       (uiop:with-output-file (stream out-file :if-exists :supersede
                                               :element-type element-type)
         ;; TODO: Could use ALEXANDRIA:COPY-STREAM.
         (write-sequence (dexador:get url) stream)))
      (t (uiop:with-output-file (stream out-file :if-exists :supersede
                                                 :element-type element-type)
           (chipz:decompress stream decompression-format
                             (dexador:get url :want-stream t))))))
  nil)
;;; Hmm, PyVista download_file returns the path, but that's because the
;;; input argument is just the basename.
;;; Is returning the path still useful here?
;;; Maybe if the out-file argument is optional...

;;; TODO: Should these functions have :OUTPUT-DIRECTORY keyword argument?
(macrolet ((define-external-example (name function-name download-name description
                                     url-spec &optional additional-description)
             (destructuring-bind (url &optional (basename (file-namestring url)))
                 (if (listp url-spec) url-spec (list url-spec))
               `(progn
                  (declaim (ftype (function (&key (:if-exists (member nil :error :supersede)))
                                            (values pathname &optional))
                                  ,download-name))
                  (defun ,download-name (&key (if-exists nil))
                    ,(format nil "Download ~A mesh and return its pathname.~%~@[~A~%~]~%Source: <~A>~%"
                             description additional-description url)
                    (let ((output-file (uiop:subpathname *cache-directory* ,basename)))
                      (ensure-directories-exist output-file)
                      (download-file ,url output-file :if-exists if-exists)
                      output-file))

                  (declaim (ftype (function ()
                                            (values mesh:triangle-mesh &optional))
                                  ,name))
                  (defun ,name ()
                    ,(format nil "Return ~A mesh." description)
                    (serdes:deserialize (,download-name)))

                  (declaim (ftype (function ()
                                            (values function &optional))
                                  ,function-name))
                  (defun ,function-name ()
                    ,(format nil "Return ~A function." description)
                    (proximity:distance-function (,name)))))))
  ;; In PyVista's example datasets, the cow and shark are quadrilateral
  ;; meshes, and the lobster and owl are open.
  (define-external-example armadillo armadillo-function download-armadillo "the Stanford armadillo"
    ("http://graphics.stanford.edu/pub/3Dscanrep/armadillo/Armadillo.ply.gz" "armadillo.ply"))
  (define-external-example bunny bunny-function download-bunny "the Stanford bunny"
    "https://github.com/OpenGP/OpenGP/raw/2c58988970231b5c8865b830ea0654e8bdbe352a/data/bunny.off"
    "This is a watertight version of the
[original Stanford bunny](http://graphics.stanford.edu/pub/3Dscanrep/bunny.tar.gz).")
  (define-external-example horse horse-function download-horse "a horse"
    "https://github.com/pyvista/vtk-data/raw/master/Data/horse.ply")
  (define-external-example spider spider-function download-spider "a spider"
    "https://github.com/pyvista/vtk-data/raw/master/Data/spider.ply"))

(declaim (ftype (function (&key (:if-exists (member nil :error :supersede)))
                          (values null &optional))
                download-all))
(defun download-all (&key (if-exists nil))
  "Download all the external datasets."
  (loop for symbol being the external-symbols in '#:cesogen/examples do
    (let ((string (string-downcase (string symbol))))
      (when (and (uiop:string-prefix-p "download-" string)
                 (not (equal string "download-file"))
                 (not (equal string "download-all")))
        (funcall symbol :if-exists if-exists)))))
;;; FIXME Return list of all downloaded-files?
;;; Like PyVista's download_file for zip?
