;;;; f3d.lisp — Wrapper for F3D 3D viewer
;;;;
;;;; SPDX-FileCopyrightText: Copyright (c) 2023 Paul A. Patience <paul@apatience.com>
;;;; SPDX-License-Identifier: MIT

;;;* Package definition

(uiop:define-package #:cesogen/contrib/f3d
  (:documentation "Wrapper for F3D 3D viewer.
See @CESOGEN-CONTRIB-F3D.")
  (:use #:common-lisp)
  (:local-nicknames (#:mesh #:cesogen/mesh)
                    (#:serdes #:cesogen/serdes)
                    (#:a #:alexandria))
  (:import-from #:pathname-utils)
  (:import-from #:shasht)
  (:import-from #:mgl-pax #:defsection))
(in-package #:cesogen/contrib/f3d)

;;;* Documentation

;;; TODO: Possibly provide an incorrigibly platform-specific RELOAD
;;; function to reload open meshes?

(defsection @cesogen-contrib-f3d (:title "Wrapper for F3D 3D viewer")
  "This package wraps the command-line interface of the 3D viewer
[F3D](https://github.com/f3d-app/f3d).

F3D includes no colormaps beyond the default, so this package includes
all of [ParaView's colormaps](https://github.com/Kitware/ParaView/blob/v5.12.0-RC1/Remoting/Views/ColorMaps.json)
for convenience, usage of which seems to be governed by the
[BSD-3-Clause license](https://github.com/Kitware/ParaView/blob/v5.12.0-RC1/Remoting/Views/LICENSE)
and additional per-colormap license information located in the colormaps
file.

Other colormaps can be added to this package by placing
`*-colormaps.json` files alongside and formatted in the same way as the
included `paraview-colormaps.json` file.
Their contents are loaded at compile-time into the +COLORMAPS+ variable,
and +COLORMAP-SOURCES+ is updated too.

The `scripts/extract-python-colormaps` script included with Cesogen
extracts
[Matplotlib](https://matplotlib.org/stable/users/explain/colors/colormaps.html),
[Colorcet](https://colorcet.holoviz.org/user_guide/index.html) and
[cmocean](https://matplotlib.org/cmocean/) colormaps for use with this
package.
Usage of those colormaps is governed by the respective projects'
licenses.
The docstring of +COLORMAP-SOURCES+ knows only about these sources and
ParaView.

For advice on choosing colormaps, consult the aforementioned sources and
also:

- [The misuse of color in science communication](https://www.nature.com/articles/s41467-020-19160-7)
- [Overview of perceptually uniform colormaps for Matplotlib](https://bids.github.io/colormap/)
- [Color map advice and resources](https://discourse.paraview.org/t/color-map-advice-and-resources/6452)"
  (render function)
  (colormap function)
  (+colormaps+ variable)
  (+colormap-sources+ variable)
  (*f3d-program* variable))

;;;* Implementation
;;;** Wrapper

(defvar *f3d-program* "f3d"
  "Name of or path to the `f3d` program.")

;;; For the keyword arguments, follow the order presented in the
;;; documentation of F3D's options [1].
;;;
;;; [1]: https://f3d.app/doc/user/OPTIONS.html
(declaim (ftype (function ((or mesh:triangle-mesh pathname list)
                           &key (:async t)
                           (:output (or null pathname))
                           (:show-background t)
                           (:print-info t)
                           (:verbose t)
                           (:up-direction (member nil :+x :-x :+y :-y :+z :-z))
                           (:show-axes t)
                           (:show-grid t)
                           (:show-edges t)
                           (:solid-color sequence)
                           (:opacity number)
                           (:roughness number)
                           (:metallic number)
                           (:background-color sequence)
                           (:window-resolution sequence)
                           (:show-filename t)
                           (:show-metadata t)
                           (:light-intensity number)
                           (:color (member :solid :points :cells))
                           (:color-array (or null string))
                           (:color-range sequence)
                           (:show-color-bar t)
                           (:colormap sequence)
                           (:camera list)
                           (:enable-ambient-occlusion t)
                           (:enable-anti-aliasing t)
                           (:enable-tone-mapping t)
                           (:extra-f3d-options list))
                          (values (or null uiop/launch-program::process-info) &optional))
                render))
(defun render (mesh-or-meshes
               &key async
                 output
                 (show-background t)
                 print-info
                 verbose
                 up-direction
                 show-axes
                 show-grid
                 show-edges
                 solid-color
                 opacity
                 roughness
                 metallic
                 background-color
                 window-resolution
                 show-filename
                 show-metadata
                 light-intensity
                 (color :solid)
                 color-array
                 color-range
                 show-color-bar
                 (colormap (colormap "Fast" "paraview")) ; Future ParaView default
                 camera
                 enable-ambient-occlusion
                 enable-anti-aliasing
                 enable-tone-mapping
                 extra-f3d-options)
  "Render MESH-OR-MESHES via F3D, invoked as *F3D-PROGRAM*.
If ASYNC is non-NIL and OUTPUT is NIL, render the mesh or meshes
asynchronously, returning a handle on the process.

The keyword arguments other than ASYNC map straightforwardly to
[F3D's options](https://f3d.app/doc/user/OPTIONS.html), though sometimes
with slight adjustments.
In particular, point and cell coloring is enabled when COLOR is :POINTS
and :CELLS, respectively, and the name of the array is specified in
COLOR-ARRAY.
Also, PRINT-INFO corresponds to F3D's `--no-render` option and CAMERA is
interpreted as a property list of camera options without the leading
`camera-` prefix.

If COLORMAP is a string, the COLORMAP function is called with it as only
argument to obtain the colormap.
To choose F3D's default, pass NIL.

Unsupported options may be specified in EXTRA-F3D-OPTIONS."
  (labels ((option (name value &optional (num-values 0))
             (let ((*print-pretty* nil)
                   (*read-default-float-format* 'double-float))
               (cond ((null value) '())
                     ((eql num-values 0)
                      (list (concatenate 'string "--" name)))
                     ((eql num-values 1)
                      (list (format nil "--~A=~A" name
                                    (typecase value
                                      (pathname (pathname-utils:native-namestring value))
                                      (t value)))))
                     (t (unless (minusp num-values)
                          (assert (eql (length value) num-values)))
                        (list (format nil "--~A=~{~A~^,~}" name (coerce value 'list)))))))
           (render-aux (files)
             (let ((cmd (append
                         (list *f3d-program*)
                         files
                         ;; Applicative options
                         (option "output" output 1)
                         (option "no-background" (not show-background))
                         (option "no-render" print-info)
                         ;; General options
                         (option "verbose" verbose)
                         (option "up" up-direction 1) ; Case does not matter
                         (option "axis" show-axes)
                         (option "grid" show-grid)
                         (option "edges" show-edges)
                         ;; Material options
                         (option "color" solid-color 3)
                         (option "opacity" opacity 1)
                         (option "roughness" roughness 1)
                         (option "metallic" metallic 1)
                         ;; Window options
                         (option "bg-color" background-color 3)
                         (option "resolution" window-resolution 2)
                         (option "filename" show-filename)
                         (option "metadata" show-metadata)
                         (option "light-intensity" light-intensity 1)
                         ;; Scientific visualization options
                         (option "scalars" (ecase color
                                             (:solid '())
                                             ((:points :cells)
                                              (if (null color-array) "" color-array)))
                                 1)
                         (option "cells" (eq color :cells))
                         (option "range" color-range 2)
                         (option "bar" show-color-bar)
                         (option "colormap" (if (stringp colormap)
                                                (colormap colormap)
                                                colormap)
                                 -1)
                         ;; Camera options
                         (destructuring-bind (&key position
                                                focal-point
                                                view-up
                                                view-angle
                                                direction
                                                zoom-factor
                                                azimuth-angle
                                                elevation-angle)
                             camera
                           (append (option "camera-position" position 3)
                                   (option "camera-focal-point" focal-point 3)
                                   (option "camera-view-up" view-up 3)
                                   (option "camera-view-angle" view-angle 1)
                                   (option "camera-direction" direction 3)
                                   (option "camera-zoom-factor" zoom-factor 1)
                                   (option "camera-azimuth-angle" azimuth-angle 1)
                                   (option "camera-elevation-angle" elevation-angle 1)))
                         ;; PostFX (OpenGL) options
                         (option "ambient-occlusion" enable-ambient-occlusion)
                         (option "anti-aliasing" enable-anti-aliasing)
                         (option "tone-mapping" enable-tone-mapping)
                         ;; Extra options
                         extra-f3d-options)))
               (cond ((and async (null output))
                      (uiop:launch-program cmd :output *standard-output*
                                               :error-output *error-output*))
                     (t (uiop:run-program cmd :output *standard-output*
                                              :error-output *error-output*)
                        nil))))
           (serialize-and-render (meshes files)
             (if (null meshes) (render-aux (reverse files))
                 (let ((mesh (pop meshes)))
                   (etypecase mesh
                     (mesh:triangle-mesh
                      (uiop:with-temporary-file (:pathname pathname :type "vtk")
                        ;; TODO: Change to :BINARY when implemented.
                        (serdes:serialize mesh pathname :format :text)
                        (serialize-and-render
                         meshes (cons (pathname-utils:native-namestring pathname) files))))
                     (pathname
                      (serialize-and-render
                       meshes (cons (pathname-utils:native-namestring mesh) files))))))))
    (serialize-and-render (a:ensure-list mesh-or-meshes) nil)))

;;;** Colormaps
;;;
;;; For now the Python colormaps include those supported by PyVista [1],
;;; i.e., Matplotlib, Colorcet and cmocean.
;;; Another source which could be added in the future is NCL [2].
;;;
;;; [1]: https://docs.pyvista.org/version/stable/examples/02-plot/cmap.html
;;; [2]: https://www.ncl.ucar.edu/Document/Graphics/color_table_gallery.shtml

;;; Download ParaView colormaps
#+(or)
(progn
  (asdf:load-system "alexandria")
  (asdf:load-system "dexador")
  (let ((url "https://github.com/Kitware/ParaView/raw/v5.12.0-RC1/Remoting/Views/ColorMaps.json")
        (output (asdf:system-relative-pathname "cesogen" "contrib/paraview-colormaps.json")))
    (uiop:with-output-file (stream output :element-type 'character :if-exists :supersede)
      (uiop:symbol-call '#:alexandria '#:copy-stream
                        (uiop:symbol-call '#:dexador '#:get url :want-stream t)
                        stream))))

;;; Extract Python colormaps
#+(or)
(uiop:with-current-directory ((asdf:system-source-directory "cesogen"))
  (uiop:run-program
   '("scripts/extract-python-colormaps" "-r" "6" "-o" "contrib")
   :error-output *error-output*))

(eval-when (:compile-toplevel :load-toplevel :execute)
  (declaim (ftype (function (pathname) (values hash-table &optional)) parse-colormaps))
  (defun parse-colormaps (pathname)
    "Return a hash table of the colormaps in PATHNAME.
The keys are the names and the values the color points of the colormaps.
The contents of PATHNAME are parsed as the JSON colormap format
supported by ParaView."
    (let* ((parsed-cmaps (uiop:with-input-file (stream pathname :element-type 'character
                                                                :if-does-not-exist nil)
                           (if (null stream) #()
                               (let ((*read-default-float-format* 'double-float))
                                 (shasht:read-json stream)))))
           (cmaps (make-hash-table :test 'equal :size (length parsed-cmaps))))
      (loop for cmap across parsed-cmaps do
        (let ((points (gethash "RGBPoints" cmap)))
          (unless (null points)  ; TODO: How to interpret IndexedColors?
            (let ((name (gethash "Name" cmap)))
              (unless (null (gethash name cmaps))
                (warn "~@<Skipping duplicate colormap ~S.~:@>" name))
              (setf (gethash name cmaps) (map '(vector double-float)
                                              (lambda (x) (float x 1d0))
                                              points))))))
      cmaps)))

(a:define-constant +colormap-sources+
    (let ((files (let ((*default-pathname-defaults*
                         (asdf:system-relative-pathname "cesogen" "contrib/")))
                   (directory "*-colormaps.json"))))
      (loop for file in files
            for name = (pathname-name file)
            collect (subseq name 0 (position #\- name :from-end t))))
  :test 'equal)

(setf (documentation '+colormap-sources+ 'variable)
      (format nil "Names of the colormap sources used as keys in +COLORMAPS+.
They include the following sources:

~:[~;- [cmocean](https://matplotlib.org/cmocean/)~%~]~
~:[~;- [Colorcet](https://colorcet.holoviz.org/)~%~]~
~:[~;- [Matplotlib](https://matplotlib.org/)~%~]~
~:[~;- [ParaView](https://github.com/Kitware/ParaView/blob/v5.12.0-RC1/Remoting/Views/ColorMaps.json)~%~]"
              (find "cmocean" +colormap-sources+ :test #'equal)
              (find "colorcet" +colormap-sources+ :test #'equal)
              (find "matplotlib" +colormap-sources+ :test #'equal)
              (find "paraview" +colormap-sources+ :test #'equal)))

(a:define-constant +colormaps+
    (let ((table (make-hash-table :test 'equal :size (length +colormap-sources+))))
      (loop for source in +colormap-sources+ do
        (setf (gethash source table)
              (parse-colormaps
               (asdf:system-relative-pathname
                "cesogen" (concatenate 'string "contrib/" source "-colormaps.json")))))
      table)
  :test 'equalp
  :documentation "Colormaps for use with RENDER's `COLORMAP` argument.")

(declaim (ftype (function (string &optional string)
                          (values (or null (simple-array double-float (*))) &optional))
                colormap))
(defun colormap (name &optional source)
  "Return the colormap NAME from SOURCE.
If SOURCE is NIL, look for NAME in all the sources in +COLORMAPS+ in the
order of +COLORMAP-SOURCES+."
  (if (null source)
      (loop for source in +colormap-sources+ do
        (let ((cmap (gethash name (gethash source +colormaps+))))
          (unless (null cmap)
            (return cmap))))
      (gethash name (gethash source +colormaps+))))
