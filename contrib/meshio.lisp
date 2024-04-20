;;;; meshio.lisp — Wrapper for meshio Python library
;;;;
;;;; SPDX-FileCopyrightText: Copyright (c) 2023 Paul A. Patience <paul@apatience.com>
;;;; SPDX-License-Identifier: MIT

;;;* Package definition

(uiop:define-package #:cesogen/contrib/meshio
  (:documentation "Wrapper for meshio Python library.
See @CESOGEN-CONTRIB-MESHIO.")
  (:use #:common-lisp)
  (:local-nicknames (#:mesh #:cesogen/mesh))
  (:import-from #:numpy-file-format)
  (:import-from #:pathname-utils)
  (:import-from #:mgl-pax #:defsection))
(in-package #:cesogen/contrib/meshio)

;;;* Documentation

(defsection @cesogen-contrib-meshio (:title "Wrapper for meshio Python library")
  "This package wraps the [meshio](https://github.com/nschloe/meshio)
Python library."
  (serialize function)
  (deserialize function))

;;;* Implementation

;;; TODO Test with Guix to see if meshio dependency can be not
;;; propagated.
;;; Though I guess anyway any other wrapper would require Python so it's
;;; not that big of a deal.
;;; TODO Ensure 64 bit indices allowed with deserialize-meshio.

;;; FIXME Need to cast the types I guess.
;;; Oh, actually, doesn't matter.
;;; I cast them when calling make-triangle-mesh.
;;; When writing I guess it doesn't matter either.
;;; There might be issues sometimes, though.
;;; Basically, figure out where it's important.
;;; E.g., when writing double, but to STL where it's unsupported...
;;; Also the problem here is that serialize-meshio :format :ply will give
;;; doubles, but serialize-ply will not.
;;; That's inconsistent.
;;;
;;;  Basically for now I always serialize as array-index and double.
;;;  And indeed, ply with serialize-meshio fails because of the types I
;;;  am writing.
;;;  It gives uint64 which is fine, but no readers can read it.
;;;  So probably would be safer to convert to uint32 if possible, and
;;;  float maybe to single-float (for eventually using the possible
;;;  :storage-type option) so that it is like the Lisp serialization.
;;;  Maybe always do that by default since it is the most portable,
;;;  and request explicitly different things.
;;;
;;; Can use np.require(array, dtype=np....)
;;; to cast within Python, but that would make it slower to read and
;;; write.
;;; So probably should keep the smallest possible for as long as
;;; possible.

;;; Could do all this by invoking the meshio CLI, but it is slower and
;;; less flexible.
;;; The tradeoff is that Python has to be available in the environment.
(defvar *python-program* "python"
  "Name of or path to the `python` program.")

(declaim (ftype (function (mesh:triangle-mesh pathname &key (:format (or null keyword)))
                          (values null &optional))
                serialize))
(defun serialize (mesh output &key format)
  "Serialize MESH to OUTPUT via the meshio Python library.
If FORMAT is non-NIL, its name is downcased and passed to meshio as file
format."
  (uiop:with-temporary-file (:pathname points-file :type "npy")
    (numpy-file-format:store-array (mesh:points mesh) points-file)
    (uiop:with-temporary-file (:pathname cells-file :type "npy")
      (numpy-file-format:store-array (mesh:cells mesh) cells-file)
      (let ((cmd (list *python-program* "-c"
                       (format nil "import numpy as np~@
                                    import meshio~@
                                    meshio.write_points_cells(~
                                        ~S, ~
                                        np.load(~S).reshape(-1, 3), ~
                                        [('triangle', np.load(~S).reshape(-1, 3))], ~
                                        file_format=~A)~%"
                               (pathname-utils:native-namestring output)
                               (pathname-utils:native-namestring points-file)
                               (pathname-utils:native-namestring cells-file)
                               (if (null format) "None"
                                   (prin1-to-string (string-downcase (symbol-name format))))))))
        (uiop:run-program cmd :error-output *error-output*))))
  nil)

(declaim (ftype (function (pathname &key (:format (or null keyword)))
                          (values mesh:triangle-mesh &optional))
                deserialize))
(defun deserialize (input &key format)
  "Deserialize the triangle mesh from INPUT via the meshio Python library.
If FORMAT is non-NIL, its name is downcased and passed to meshio as file
format."
  (uiop:with-temporary-file (:pathname points-file :type "npy")
    (uiop:with-temporary-file (:pathname cells-file :type "npy")
      (let ((cmd (list *python-program* "-c"
                       (format nil "import numpy as np~@
                                    import meshio~@
                                    mesh = meshio.read(~S, ~A)~@
                                    np.save(~S, mesh.points.flatten(), ~
                                            allow_pickle=False)~@
                                    np.save(~S, mesh.cells_dict['triangle'].flatten(), ~
                                            allow_pickle=False)~%"
                               (pathname-utils:native-namestring input)
                               (if (null format) "None"
                                   (prin1-to-string (string-downcase (symbol-name format))))
                               (pathname-utils:native-namestring points-file)
                               (pathname-utils:native-namestring cells-file)))))
        (uiop:run-program cmd :error-output *error-output*))
      ;; meshio does not check that the indices point inside the points
      ;; vector, so have CESOGEN/MESH:MAKE-TRIANGLE-MESH do it.
      (mesh:make-triangle-mesh (numpy-file-format:load-array points-file)
                               (numpy-file-format:load-array cells-file)))))
