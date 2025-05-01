;;;; test-sdf-errors.lisp — Test discretization error of SDF combinations
;;;;
;;;; SPDX-FileCopyrightText: Copyright (c) 2023 Paul A. Patience <paul@apatience.com>
;;;; SPDX-License-Identifier: MIT

;;;* Package definition

(uiop:define-package #:cesogen/scripts/test-sdf-errors
  (:use #:common-lisp)
  (:local-nicknames (#:mesh #:cesogen/mesh)
                    (#:contour #:cesogen/contour)
                    (#:f #:cesogen/fields)
                    (#:proximity #:cesogen/proximity)
                    (#:serdes #:cesogen/serdes)
                    (#:tpms #:cesogen/tpms)
                    (#:examples #:cesogen/examples)
                    (#:f3d #:cesogen/contrib/f3d)
                    (#:tabular #:cesogen/contrib/tabular)
                    (#:a #:alexandria))
  (:import-from #:cesogen/cli)
  (:import-from #:float-features)
  (:import-from #:pathname-utils)
  (:import-from #:trivial-benchmark)
  (:import-from #:shasht))
(in-package #:cesogen/scripts/test-sdf-errors)

;;;* Implementation
;;;** Helpers

(defvar *dsv-client* (make-instance 'tabular:dsv-client))

(defun firstn (n list)
  (loop repeat n for el in list collect el))

(defun ensure-pathname-type (pathname type)
  (uiop:subpathname pathname (pathname-name pathname) :type type))

(defun sdf-intersection (function &rest more-functions)
  (reduce (lambda (a b)
            (f::sdf-lambda* (point)
              (f:intersection ((a)) ((b)))))
          more-functions
          :initial-value function))

;;; TODO: Maybe add this to MESH:MAKE-UNIFORM-MESH?
(defun make-uniform-mesh* (bounds min-dimension)
  (let ((spacing (/ (min (- (aref bounds 3) (aref bounds 0))
                         (- (aref bounds 4) (aref bounds 1))
                         (- (aref bounds 5) (aref bounds 2)))
                    (1- min-dimension))))
    (mesh:make-uniform-mesh bounds :spacing (vector spacing spacing spacing))))

(defun add-distances (mesh function &key (reference-distance 1))
  "Add point and cell center distance data from MESH to FUNCTION.
Mutates MESH."
  (let ((point-distances (mesh:point-distances mesh function))
        (cell-distances (mesh:cell-distances mesh function)))
    (loop for i below (length point-distances) do
      (setf (aref point-distances i) (/ (aref point-distances i) reference-distance)))
    (loop for i below (length cell-distances) do
      (setf (aref cell-distances i) (/ (aref cell-distances i) reference-distance)))
    (setf (gethash "distance" (mesh:point-data mesh)) point-distances
          (gethash "distance" (mesh:cell-data mesh)) cell-distances))
  mesh)

(defun contour-with-distances (grid field &key (reference-function field)
                                            (reference-distance 1))
  "CONTOUR:CONTOUR, adding distances and computing errors.
Return as multiple values the mesh, the L² global error on the points,
the maximum distance of the points to REFERENCE-FUNCTION, the L² global
error on the cell centers and the maximum distance of the cell centers
to REFERENCE-FUNCTION."
  (declare (optimize speed)
           #+sbcl (sb-ext:muffle-conditions sb-ext:compiler-note))
  (let* ((mesh (add-distances (contour:contour grid field) reference-function
                              :reference-distance reference-distance))
         (point-distances (gethash "distance" (mesh:point-data mesh)))
         (cell-distances (gethash "distance" (mesh:cell-data mesh))))
    (declare ((simple-array double-float (*)) point-distances cell-distances))
    (flet ((vnorm (v)
             (sqrt (loop for el double-float across v
                         sum (* el el) into sum double-float
                         finally (return sum))))
           (vmax (v)
             (loop with max = 0d0 for el across v
                   do (when (> el max) (setf max el))
                   finally (return max))))
      (declare (inline vnorm vmax))
      (values mesh
              (/ (vnorm point-distances) (length point-distances))
              (vmax point-distances)
              (/ (vnorm cell-distances) (length cell-distances))
              (vmax cell-distances)))))

;;;** First script: increase resolution to see color changes

;;; This script is actually essentially calling Cesogen several times
;;; with a different grid each time.
;;; So eventually it will be replaced by a script which invokes the
;;; regular Cesogen, possibly written directly in the article babel
;;; blocks.
;;;
;;; Cesogen just needs the --compute-distances option.

(defun contour*-many (grids field)
  "Honors CL:*DEFAULT-PATHNAME-DEFAULTS*.
Writes files starting with NAME-PREFIX followed by the dimensions of the
mesh, into the directory CL:*DEFAULT-PATHNAME-DEFAULTS*."
  (let* ((num-grids (length grids))
         (dimensions (make-array num-grids))
         (meshes (make-array num-grids))
         (l2-points (make-array num-grids :element-type 'double-float))
         (max-points (make-array num-grids :element-type 'double-float))
         (l2-cells (make-array num-grids :element-type 'double-float))
         (max-cells (make-array num-grids :element-type 'double-float))
         (i 0))
    (map nil (lambda (grid)
               (multiple-value-bind (mesh l2-ps max-ps l2-cs max-cs)
                   (contour-with-distances grid field)
                 (setf (aref dimensions i) (mesh:dimensions grid)
                       (aref meshes i) mesh
                       (aref l2-points i) l2-ps
                       (aref max-points i) max-ps
                       (aref l2-cells i) l2-cs
                       (aref max-cells i) max-cs))
               (incf i))
         grids)
    (let ((table (make-hash-table :test 'eq :size 6)))
      (setf (gethash 'dimensions table) dimensions
            (gethash 'meshes table) meshes
            (gethash 'l2-points table) l2-points
            (gethash 'max-points table) max-points
            (gethash 'l2-cells table) l2-cells
            (gethash 'max-cells table) max-cells)
      table)))

;;; Right, having a transformation to print the mesh dimensions rather
;;; than having to add another column would be nice.
;;;
;;; And also printing by row, because that's what CL:MAP would return
;;; when applied to all the elements of each row.
;;;
;;; Anyway, this is good; the more I do data analysis in CL, the more I
;;; will see what operations are practical to have.
;;; That's the only way to progress and learn.
;;; The operations I like in computational geometry it is because I had
;;; to use them.
;;; Basically, the first, most practical operation I needed was a way to
;;; serialize tabular data.

;;; NAME-PREFIX or NAME or other?
(defun format-results (results &key (name-prefix "out"))
  "Honors CL:*DEFAULT-PATHNAME-DEFAULTS*.
Writes files starting with NAME-PREFIX followed by the dimensions of the
mesh, into the directory CL:*DEFAULT-PATHNAME-DEFAULTS*."
  (let ((results (a:copy-hash-table results)))
    (setf (gethash 'dimensions results)
          (map 'vector (lambda (ds)
                         (let ((*print-pretty* nil))
                           (format nil "~Ax~Ax~A" (aref ds 0) (aref ds 1) (aref ds 2))))
               (gethash 'dimensions results)))
    (tabular:serialize *dsv-client* results *standard-output*
                       :columns '(dimensions l2-points max-points l2-cells max-cells)
                       :header '("dims" "l2_points" "max_points" "l2_cells" "max_cells"))
    (loop for dims across (gethash 'dimensions results)
          for mesh across (gethash 'meshes results)
          do (let ((pathname (uiop:merge-pathnames*
                              (concatenate 'string name-prefix "-" dims ".vtk")
                              *default-pathname-defaults*)))
               (ensure-directories-exist pathname)
               (serdes:serialize mesh pathname :format :text)
               (f3d:render pathname
                           :output (ensure-pathname-type pathname "png")
                           :show-background nil
                           :up-direction :+z
                           :color :points
                           :color-array "distance"
                           :show-color-bar t
                           :show-filename t
                           :show-metadata t
                           :enable-ambient-occlusion t
                           :enable-tone-mapping t)))))

#+(or)
(progn
  (defvar *results*)
  (setf *results*
        (let* ((mesh (examples:bunny))
               (bounds (mesh:bounds mesh))
               (mesh-sdf (proximity:distance-function mesh)))
          (contour*-many
           (list (make-uniform-mesh* bounds 30)
                 (make-uniform-mesh* bounds 60)
                 (make-uniform-mesh* bounds 90)
                 ;; (make-uniform-mesh* bounds 120)
                 )
           #+(or) mesh
           (f::sdf-lambda* (point)
             (f:intersection (f:offset (f:scale (tpms:gyroid) #(100 100 100))
                                       0.5d0)
                             ((mesh-sdf))))))))

#+(or)
(tabular:serialize *dsv-client* *results* *standard-output*
                   :columns '(l2-points max-points l2-cells max-cells)
                   :header '("l2_points" "max_points" "l2_cells" "max_cells"))

#+(or)
(let* ((*default-pathname-defaults* (pathname-utils:parse-unix-namestring
                                     "/tmp/cesogen/lala/")))
  (format-results *results* :name-prefix "out"))

#+(or)
(progn
  (defvar *object-file*
    (uiop:with-temporary-file (:pathname pathname :type "vtk" :keep t)
      pathname))
  (defvar *object-function*)
  (defvar *object-bounds*)
  (let* ((mesh (examples:bunny))
         (mesh-sdf (proximity:distance-function mesh)))
    (setf *object-function* (f::sdf-lambda* (point)
                              (f:intersection
                               (f:offset (f:scale (tpms:gyroid) #(100 100 100)) 0.5d0)
                               ((mesh-sdf))))
          *object-bounds* (mesh:bounds mesh))))
#+(or)
(progn (delete-file *object-file*) (makunbound '*object-file*))
#+(or)
(serdes:serialize (add-distances (contour:contour (make-uniform-mesh* *object-bounds* 60)
                                                  *object-function*)
                                 *object-function*)
                  *object-file* :format :text)
#+(or)
;;; Fast is going to be the new paraview default.
;;; New version of Fast in 5.12.0-RC2
;;; (https://gitlab.kitware.com/paraview/paraview/-/issues/22392).
(f3d:render *object-file* :up-direction :+z
                          :show-filename t
                          :show-metadata t
                          :color :points
                          :color-array "distance"
                          :show-color-bar t
                          :enable-ambient-occlusion t
                          :enable-tone-mapping t)

;;;** Hierarchical cellular solid

;;; FIXME: The camera position is hardcoded for
;;; *BUNNY-EXPERIMENT-SDFS*.
;;; TODO: Add RENDER-OPTIONS argument and other arguments.
(defun generate-hierarchical-cellular-solid (grid functions &key camera)
  ;; Can increase the resolution as much as I want, and the quality of the
  ;; image will be better.
  ;; But it increases file size.
  ;; But if the image is going into the PDF, it will be small.
  (let ((reference-distance (let* ((bounds (mesh:bounds grid))
                                   (dx (- (aref bounds 3) (aref bounds 0)))
                                   (dy (- (aref bounds 4) (aref bounds 1)))
                                   (dz (- (aref bounds 5) (aref bounds 2))))
                              (sqrt (+ (* dx dx) (* dy dy) (* dz dz))))))
    (flet ((contour+export (function filename)
             (let ((pathname (uiop:merge-pathnames* filename *default-pathname-defaults*)))
               (serdes:serialize (contour-with-distances grid function
                                                         :reference-distance reference-distance)
                                 pathname :format :text)
               (f3d:render pathname
                           :output (ensure-pathname-type pathname "png")
                           :show-background nil
                           :up-direction :+z
                           :camera camera
                           :enable-ambient-occlusion t
                           :enable-tone-mapping t
                           :window-resolution #(800 800)))))
      (contour+export (first functions) "original0.vtk")
      (loop for i from 1 for function in (rest functions) do
        (contour+export function (format nil "original~A.vtk" i))
        (contour+export (apply #'sdf-intersection (firstn (1+ i) functions))
                        (format nil "intersection~A.vtk" i))))))

#+(or)                                  ; This is what is in the article. TODO: Conserve it somewhere.
(let ((*default-pathname-defaults* (asdf:system-relative-pathname
                                    "cesogen" "papers/cesogen/fig/hierarchical/")))
  (ensure-directories-exist *default-pathname-defaults*)
  (generate-hierarchical-cellular-solid
   (mesh:make-uniform-mesh #(-4 -4 -4 4 4 4) :dimensions #(130 130 130))
   (list
    (f::sdf-lambda* (point) (f:scale (f:ball) #(5 5 5)))
    (f::sdf-lambda* (point) (f:scale (tpms:p-surface) #(4 4 4)))
    (f::sdf-lambda* (point) (f:scale (tpms:d-surface) #(3.75 3.75 3.75)))
    (f::sdf-lambda* (point) (f:scale (tpms:gyroid) #(1.25 1.25 1.25))))
   :camera '(:position (25 20 20))))

#+(or)                                  ; Old
(let ((*default-pathname-defaults* (uiop:merge-pathnames* "few-combinations/" *temporary-directory*)))
  (ensure-directories-exist *default-pathname-defaults*)
  (generate-hierarchical-cellular-solid
   (mesh:make-uniform-mesh (mesh:bounds (examples:bunny)) :dimensions #(100 100 100))
   (list
    (examples:bunny-function)
    (f::sdf-lambda* (point) (f:move (f:offset (f:ball) 70d0) #(-60d0 0d0 100d0)))
    (f::sdf-lambda* (point) (f:scale (f:offset (tpms:gyroid) 0.5d0) #(100 100 100)))
    (f::sdf-lambda* (point) (f:scale (f:offset (tpms:p-surface) 0.3d0) #(25 25 25))))))

;;;** Roundtrip serialization

(defun test-serialize-roundtrip (grid function &key (n 1))
  (let ((meshes (make-array n :adjustable t :fill-pointer 0))
        (l2-points (make-array n :element-type 'double-float :adjustable t :fill-pointer 0))
        (max-points (make-array n :element-type 'double-float :adjustable t :fill-pointer 0))
        (l2-cells (make-array n :element-type 'double-float :adjustable t :fill-pointer 0))
        (max-cells (make-array n :element-type 'double-float :adjustable t :fill-pointer 0))
        (reference-distance (let* ((bounds (mesh:bounds grid))
                                   (dx (- (aref bounds 3) (aref bounds 0)))
                                   (dy (- (aref bounds 4) (aref bounds 1)))
                                   (dz (- (aref bounds 5) (aref bounds 2))))
                              (sqrt (+ (* dx dx) (* dy dy) (* dz dz)))))
        (reference function))
    (handler-case
        (loop for i below n
              for function = reference then (proximity:distance-function
                                             (serdes:deserialize ply))
              for stem = (format nil "roundtrip~A" i)
              for vtk = (uiop:subpathname *default-pathname-defaults* stem :type "vtk")
              for ply = (uiop:subpathname *default-pathname-defaults* stem :type "ply")
              do (multiple-value-bind (mesh l2-ps max-ps l2-cs max-cs)
                     (contour-with-distances grid function :reference-function reference
                                                           :reference-distance reference-distance)
                   (vector-push-extend mesh meshes)
                   (vector-push-extend l2-ps l2-points)
                   (vector-push-extend max-ps max-points)
                   (vector-push-extend l2-cs l2-cells)
                   (vector-push-extend max-cs max-cells)
                   (serdes:serialize mesh vtk :format :text)
                   (serdes:serialize mesh ply)))
      (error (e)
        (format *error-output* "Error during roundtrip serialization: ~A~%" e)))
    (let ((table (make-hash-table :test 'eq :size 5)))
      (setf (gethash 'meshes table) (copy-seq meshes)
            (gethash 'l2-points table) (copy-seq l2-points)
            (gethash 'max-points table) (copy-seq max-points)
            (gethash 'l2-cells table) (copy-seq l2-cells)
            (gethash 'max-cells table) (copy-seq max-cells))
      table)))

(defvar *serialize-roundtrip-results*)

;;; TODO: Try to get an artifact?
;;; TODO: Normalize the to sizes 1.
#+(or)
(let ((*default-pathname-defaults* (asdf:system-relative-pathname
                                    "cesogen" "papers/cesogen/fig/roundtrip/")))
  (ensure-directories-exist *default-pathname-defaults*)
  (setf *serialize-roundtrip-results*
        (test-serialize-roundtrip (mesh:make-uniform-mesh #(-4 -4 -4 4 4 4) :dimensions #(100 100 100))
                                  (f::sdf-lambda* (point)
                                    (f:intersection
                                     (f:scale (f:ball) #(4 4 4))
                                     (f:scale (tpms:gyroid) #(4 4 4))))
                                  :n 30)))
#+(or)
(tabular:serialize *dsv-client* *serialize-roundtrip-results* *standard-output*
                   :columns '(l2-points max-points l2-cells max-cells)
                   :header '("l2_points" "max_points" "l2_cells" "max_cells"))

#+(or)                                  ; Used ParaView instead for the log-scale colormap
(loop for pathname in (list (asdf:system-relative-pathname
                             "cesogen" "papers/cesogen/fig/roundtrip/roundtrip0.vtk")
                            (asdf:system-relative-pathname
                             "cesogen" "papers/cesogen/fig/roundtrip/roundtrip15.vtk"))
      do (f3d:render pathname
                     :output (ensure-pathname-type pathname "png")
                     :show-background nil
                     :up-direction :+z
                     :color :cells
                     :color-array "distance"
                     :color-range (list 0 (reduce #'max (gethash 'max-cells
                                                                 *serialize-roundtrip-results*)))
                     :show-color-bar t
                     :enable-ambient-occlusion t
                     :enable-tone-mapping t))

#+(or)
(let ((*default-pathname-defaults* #p"/tmp/cesogen/coarse-ball-50/"))
  (ensure-directories-exist *default-pathname-defaults*)
  (test-serialize-roundtrip (mesh:make-uniform-mesh #(-20 -20 -20 20 20 20) :dimensions #(50 50 50))
                            (f::sdf-lambda* (point)
                              (f:intersection
                               (f:scale (f:ball) #(20 20 20))
                               (f:scale (f:offset (tpms:gyroid) 0.5d0) #(100 100 100))))
                             :n 30))    ; On roundtrip-21 an artifact appears.

;;;** Direct serialization

(defun test-serialize-direct (grid functions)
  (let ((meshes (make-array 0 :adjustable t :fill-pointer 0))
        (l2-points (make-array 0 :element-type 'double-float :adjustable t :fill-pointer 0))
        (max-points (make-array 0 :element-type 'double-float :adjustable t :fill-pointer 0))
        (l2-cells (make-array 0 :element-type 'double-float :adjustable t :fill-pointer 0))
        (max-cells (make-array 0 :element-type 'double-float :adjustable t :fill-pointer 0))
        (reference-distance (let* ((bounds (mesh:bounds grid))
                                   (dx (- (aref bounds 3) (aref bounds 0)))
                                   (dy (- (aref bounds 4) (aref bounds 1)))
                                   (dz (- (aref bounds 5) (aref bounds 2))))
                              (sqrt (+ (* dx dx) (* dy dy) (* dz dz))))))
    (handler-case
        (loop for raw-function in functions
              for function = raw-function then (f::sdf-lambda* (point)
                                                 (f:intersection ((raw-function)) ((function))))
              for i from 0
              for stem = (format nil "direct~A" i)
              for vtk = (uiop:subpathname *default-pathname-defaults* stem :type "vtk")
              do (multiple-value-bind (mesh l2-ps max-ps l2-cs max-cs)
                     (contour-with-distances grid function :reference-distance reference-distance)
                   (vector-push-extend mesh meshes)
                   (vector-push-extend l2-ps l2-points)
                   (vector-push-extend max-ps max-points)
                   (vector-push-extend l2-cs l2-cells)
                   (vector-push-extend max-cs max-cells)
                   (serdes:serialize mesh vtk :format :text)))
      (error (e)
        (format *error-output* "Error during direct serialization: ~A~%" e)))
    (let ((table (make-hash-table :test 'eq :size 5)))
      (setf (gethash 'meshes table) (copy-seq meshes)
            (gethash 'l2-points table) (copy-seq l2-points)
            (gethash 'max-points table) (copy-seq max-points)
            (gethash 'l2-cells table) (copy-seq l2-cells)
            (gethash 'max-cells table) (copy-seq max-cells))
      table)))

(defvar *serialize-direct-results*)

#+(or)
(let ((*default-pathname-defaults* (asdf:system-relative-pathname
                                    "cesogen" "papers/cesogen/fig/hierarchical/")))
  (ensure-directories-exist *default-pathname-defaults*)
  (setf *serialize-direct-results*
        (test-serialize-direct (mesh:make-uniform-mesh #(-4 -4 -4 4 4 4) :dimensions #(130 130 130))
                               (list (f::sdf-lambda* (point)
                                       (f:intersection (f:scale (f:ball) #(5 5 5))
                                                       (f:scale (f:box) #(4 4 4))))
                                     (f::sdf-lambda* (point) (f:scale (tpms:p-surface) #(4 4 4)))
                                     (f::sdf-lambda* (point) (f:scale (tpms:d-surface) #(3.75 3.75 3.75)))
                                     (f::sdf-lambda* (point) (f:scale (tpms:gyroid) #(1.25 1.25 1.25)))))))

#+(or)
(tabular:serialize *dsv-client* *serialize-direct-results* *standard-output*
                   :columns '(l2-points max-points l2-cells max-cells)
                   :header '("l2_points" "max_points" "l2_cells" "max_cells"))

;;;** Sequential serialization

;;; Essentially unrolls SEQUENTIAL-INTERSECTION*, but generating VTK file
;;; too, and thus more efficient than the equivalent would be.
(defun test-serialize-sequential (grid functions)
  (let ((meshes (make-array 0 :adjustable t :fill-pointer 0))
        (l2-points (make-array 0 :element-type 'double-float :adjustable t :fill-pointer 0))
        (max-points (make-array 0 :element-type 'double-float :adjustable t :fill-pointer 0))
        (l2-cells (make-array 0 :element-type 'double-float :adjustable t :fill-pointer 0))
        (max-cells (make-array 0 :element-type 'double-float :adjustable t :fill-pointer 0))
        (reference-distance (let* ((bounds (mesh:bounds grid))
                                   (dx (- (aref bounds 3) (aref bounds 0)))
                                   (dy (- (aref bounds 4) (aref bounds 1)))
                                   (dz (- (aref bounds 5) (aref bounds 2))))
                              (sqrt (+ (* dx dx) (* dy dy) (* dz dz))))))
    (handler-case
        (loop for raw-function in functions
              for reference = raw-function then (f::sdf-lambda* (point)
                                                  (f:intersection ((raw-function)) ((reference))))
              for function = raw-function then (let ((mesh-sdf (proximity:distance-function
                                                                (serdes:deserialize ply))))
                                                 (f::sdf-lambda* (point)
                                                   (f:intersection ((raw-function)) ((mesh-sdf)))))
              for i from 0
              for stem = (format nil "sequential~A" i)
              for vtk = (uiop:subpathname *default-pathname-defaults* stem :type "vtk")
              for ply = (uiop:subpathname *default-pathname-defaults* stem :type "ply")
              do (multiple-value-bind (mesh l2-ps max-ps l2-cs max-cs)
                     (contour-with-distances grid function :reference-function reference
                                                           :reference-distance reference-distance)
                   (vector-push-extend mesh meshes)
                   (vector-push-extend l2-ps l2-points)
                   (vector-push-extend max-ps max-points)
                   (vector-push-extend l2-cs l2-cells)
                   (vector-push-extend max-cs max-cells)
                   (serdes:serialize mesh vtk :format :text)
                   (serdes:serialize mesh ply)))
      (error (e)
        (format *error-output* "Error during sequential serialization: ~A~%" e)))
    (let ((table (make-hash-table :test 'eq :size 5)))
      (setf (gethash 'meshes table) (copy-seq meshes)
            (gethash 'l2-points table) (copy-seq l2-points)
            (gethash 'max-points table) (copy-seq max-points)
            (gethash 'l2-cells table) (copy-seq l2-cells)
            (gethash 'max-cells table) (copy-seq max-cells))
      table)))

(defvar *serialize-sequential-results*)

;;; THINKING
;;; So what, do I put figures of the last two generated?
;;; With data of all?
;;; To show how bad it gets?
;;; I can put one data point to show the resulting one, but is there a reason for it?
;;; Should I put data for all of the succeeding ones?
;;; Yes, I think I should.
;;;
;;; So data for all successful ones, two plots.
;;; Then for figures, the two that succeed.
;;; Actually, the figures end up with the same wrong distance, i.e., the ball distances from the beginning.
;;; That's why the max distances are the same.
;;; So the data is pretty pointless, I guess.
;;; Aha, no, it's just because I didn't use the box.
;;;
;;; No need for timing information.
;;;
;;; So I already collect the data below here.
;;; The figures is directly from here too.
;;; Just TODO need to make for the succeeding one, collect the data.
#+(or)
(let ((*default-pathname-defaults* (asdf:system-relative-pathname
                                    "cesogen" "papers/cesogen/fig/hierarchical/")))
  (ensure-directories-exist *default-pathname-defaults*)
  (setf *serialize-sequential-results*
        (test-serialize-sequential (mesh:make-uniform-mesh #(-4 -4 -4 4 4 4) :dimensions #(130 130 130))
                                   (list (f::sdf-lambda* (point) (f:intersection (f:scale (f:ball) #(5 5 5))
                                                                                 (f:scale (f:box) #(4 4 4))))
                                         (f::sdf-lambda* (point) (f:scale (tpms:p-surface) #(4 4 4)))
                                         (f::sdf-lambda* (point) (f:scale (tpms:d-surface) #(3.75 3.75 3.75)))
                                         (f::sdf-lambda* (point) (f:scale (tpms:gyroid) #(1.25 1.25 1.25)))))))

#+(or)
(tabular:serialize *dsv-client* *serialize-sequential-results* *standard-output*
                   :columns '(l2-points max-points l2-cells max-cells)
                   :header '("l2_points" "max_points" "l2_cells" "max_cells"))

;;;* Old article code
;;; Need REVIEW
;;; (and ocd was unsure if I copied it correctly or that it was mine...)

(defvar *temporary-directory* (uiop:merge-pathnames* "cesogen/" uiop:*temporary-directory*))
(ensure-directories-exist *temporary-directory*)

(examples:download-armadillo)
(examples:download-bunny)

(defvar *bunny-experiment-sdfs*
  (list (examples:bunny-function)
        (f::sdf-lambda* (point) (f:move (f:offset (f:ball) 70d0) #(-60d0 0d0 100d0)))
        (f::sdf-lambda* (point) (f:scale (f:offset (tpms:gyroid) 0.5d0) #(100 100 100)))
        (f::sdf-lambda* (point) (f:scale (f:offset (tpms:p-surface) 0.3d0) #(25 25 25)))))

(defvar *timer* (benchmark:make-timer))

(defmacro with-metric-sampling ((metrics &key (n 1) (timer '*timer*)) &body body)
  (let ((metric (gensym (string 'metric))))
    `(unwind-protect
          (progn
            (loop repeat ,n do
              (benchmark:with-sampling (,timer) ,@body))
            (loop for ,metric in ',metrics
                  collect
                  (let ((,metric (find ,metric (benchmark:metrics ,timer)
                                       :test (lambda (a b) (eql a (class-name (class-of b)))))))
                    (benchmark:compute :total ,metric))))
       (benchmark:reset ,timer))))

(defun sequential-intersection (grid function &rest functions)
  (uiop:with-temporary-file (:pathname pathname :type "ply")
    (reduce (lambda (f g)
              (serdes:serialize
               (contour:contour grid (f::sdf-lambda* (point) (f:intersection ((f)) ((g)))))
               pathname)
              (proximity:distance-function (serdes:deserialize pathname)))
            functions :initial-value function)))

;;; TODO Add option to not calculate distances?
;;; So basically just confirming the generation is good.
;;;
;;; Actually, sequential-intersection could base itself on the previous
;;; ones, to save some time.
;;; But whatever...
(defun compute-combinations (grid my-sdfs)
  (labels ((output-file (file) (uiop:merge-pathnames* file *default-pathname-defaults*))
           (l2-norm (v) (sqrt (loop for el across v sum (* el el))))
           (max-dist (v) (loop for el across v maximize el))
           (print-mesh-info (mesh real-time name)
             (let ((point-distances (gethash "distance" (mesh:point-data mesh)))
                   (cell-distances (gethash "distance" (mesh:cell-data mesh)))
                   (*read-default-float-format* 'double-float))
               (format t "~A	~,2F	~,2E	~,2E	~,2E	~,2E~%"
                       name real-time
                       (/ (l2-norm point-distances) (length point-distances))
                       (max-dist point-distances)
                       (/ (l2-norm cell-distances) (length cell-distances))
                       (max-dist cell-distances))))
           (contour-and-report (sdfs intersection name)
             (let* ((function nil)
                    (mesh nil)
                    (real-time
                      (first
                       (with-metric-sampling ((benchmark:real-time) :n 1)
                         (setf function (apply intersection sdfs)
                               mesh (contour:contour grid function))))))
               (print-mesh-info (add-distances mesh (apply #'sdf-intersection sdfs))
                                real-time name)
               (serdes:serialize mesh (output-file (concatenate 'string name ".vtk"))
                                 ;; TODO: Change to :BINARY when implemented.
                                 :format :text))))
    (format t "Mesh	Time (s)	L² points	Max points	L² cells	Max cells~%")
    ;; NOTE: The SDF was already read at this point.
    ;; Should we not?
    (contour-and-report (list (first my-sdfs)) #'identity "original")
    (loop for i from 2 upto (length my-sdfs)
          for sdfs = (subseq my-sdfs 0 i)
          do (contour-and-report sdfs #'sdf-intersection (format nil "direct-~A" i)))
    (loop for i from 2 upto (length my-sdfs)
          for sdfs = (subseq my-sdfs 0 i)
          do (contour-and-report sdfs (a:curry #'sequential-intersection grid)
                                 (format nil "sequential-~A" i)))))

(defun sequential-intersection* (grid function &rest functions)
  (uiop:with-temporary-file (:pathname pathname :type "ply")
    (reduce (lambda (f g)
              (serdes:serialize
               (contour:contour grid (f::sdf-lambda* (point) (f:intersection ((f)) ((g)))))
               pathname)
              (proximity:distance-function (serdes:deserialize pathname)))
            functions :initial-value function)))

;; TODO ASLI API:
;; Probably just like cesogen/cli:generate.
;; So need to figure out what that API is.
;; I suppose it takes the string definition.
;; But then need to parse it specifically for ASLI.
;; Bah, can just take it from cesogen/fields,
;; And allow only what it supports, i.e., dilate, etc.

;; This is quite untested.
;; Also, I think the ASLI wrapper does not correctly find the name of
;; the generated file to rename it.
#+(or)
(defun test-serialize-sequential/asli (grid initial-function-and-tpms-specs)
  (ensure-directories-exist *default-pathname-defaults*)
  (let ((mesh (contour:contour grid (pop initial-function-and-tpms-specs)))
        (stl0 (uiop:subpathname *default-pathname-defaults* "sequential-0.stl")))
    (serdes:serialize mesh stl0)
    (loop for prev-stl = stl0 then stl
          for spec in initial-function-and-tpms-specs
          for i from 1
          for stl = (uiop:subpathname *default-pathname-defaults*
                                      (format nil "sequential-~A.stl" i))
          do (isorfgen/wrappers/asli:combine-and-polygonize-to-stream
              (list prev-stl spec) :output stl :verbose t))))

;; FIXME The issue is when isovalue relative given as 0, ASLI errors out
;; then with a very unhelpful message (“error with filename” or
;; something).
#+(or)
(let ((*default-pathname-defaults* #p"/tmp/cesogen/asli/"))
  (test-serialize-sequential/asli (mesh:make-uniform-mesh #(-4 -4 -4 4 4 4) :dimensions #(100 100 100))
                                  (list
                                   (f::sdf-lambda* (point) (f:scale (f:ball) #(4 4 4)))
                                   (list :gyroid :cell-size 4d0 :isovalue 0.5d0))))

;; ASLI does major simplification of mesh.

;; FIXME error signaled when mesh is empty and computing max index size
;; is confusing.
;; should report that no indices present, or maybe just return the
;; smallest size.

#+(or) (f3d:render (list #p"/tmp/seq1.vtk" #p"/tmp/seq2.vtk" #p"/tmp/seq3.vtk" #p"/tmp/seq4.vtk")
                   :up-direction :+z :color :cells :show-color-bar t :show-filename t)

#+(or)
(let ((grid (mesh:make-uniform-mesh (mesh:bounds (examples:bunny)) :dimensions #(100 100 100))))
  (serdes:serialize
   (contour-with-distances
    grid
    (sequential-intersection*
     grid (examples:bunny-function)
     (f::sdf-lambda* (point) (f:scale (f:offset (tpms:gyroid) 0.5d0) #(100 100 100)))))
   #p"/tmp/seq.vtk"
   :format :text))

#+(or)
(let ((grid (mesh:make-uniform-mesh (mesh:bounds (examples:bunny)) :dimensions #(100 100 100))))
  (serdes:serialize
   (contour-with-distances
    grid
    (let ((bunny-sdf (examples:bunny-function)))
      (f::sdf-lambda* (point)
        (f:intersection
         ((bunny-sdf))
         (f:scale (f:offset (tpms:gyroid) 0.5d0) #(100 100 100))))))
   #p"/tmp/direct.vtk"
   :format :text))

#+(or) (f3d:render (list #p"/tmp/direct.vtk" #p"/tmp/seq.vtk")
                   :up-direction :+z :color :cells :show-color-bar t :show-filename t)



;;; FIXME Print the time taken. Include initial serialization?
;;; All on one line.
;;; Return the values too or not?
;;;
;;; Hmm, ahh, removing the serialization from the timing makes consistent
;;; the times, because when the mesh has more stuff it takes longer to
;;; serialize, that's why the original was taking more time than the
;;; direct ones.
;;; And in fact, the reading should not be exactly consistent since there
;;; may be fewer triangles.
;;; FIXME Some random triangles appearing out of the way in final
;;; sequential...
#+(or)
(let ((*default-pathname-defaults* (uiop:merge-pathnames* "few-combinations/" *temporary-directory*)))
  (ensure-directories-exist *default-pathname-defaults*)
  (compute-combinations
   (mesh:make-uniform-mesh (mesh:bounds (examples:bunny)) :dimensions #(100 100 100))
   *bunny-experiment-sdfs*))

#+(or)
(let ((*default-pathname-defaults* (uiop:merge-pathnames* "test-combinations/" *temporary-directory*)))
  (ensure-directories-exist *default-pathname-defaults*)
  (compute-combinations
   (mesh:make-uniform-mesh (mesh:bounds (examples:bunny)) :dimensions #(100 100 100))
   (list (examples:bunny-function)
         (f::sdf-lambda* (point) (f:move (f:offset (f:ball) 70d0) #(-60d0 0d0 100d0)))
         (f::sdf-lambda* (point) (f:scale (f:offset (tpms:gyroid) 0.5d0) #(100 100 100)))
         ;; (f::sdf-lambda* (point) (f:scale (f:offset (tpms:p-surface) 0.3d0) #(25 25 25)))
         )))

;;; FIXME In the sequential experiment, there are artifacts that appear.
;;; And also, at one point the artifacts start to be treated as part of
;;; the reference mesh and the max distance decreases.
#+(or)
(let ((*default-pathname-defaults* (uiop:merge-pathnames* "many-combinations-50/" *temporary-directory*)))
  (ensure-directories-exist *default-pathname-defaults*)
  (progn ;; uiop:with-output-file (*standard-output* (uiop:merge-pathnames* "many-combinations.dat" *default-pathname-defaults*))
    (compute-combinations
     (mesh:make-uniform-mesh (mesh:bounds (examples:bunny)) :dimensions #(50 50 50))
     (list (examples:bunny-function)
           (f::sdf-lambda* (point) (f:scale (f:offset (tpms:gyroid) 0.5d0) #(100 100 100)))
           (f::sdf-lambda* (point) (f:scale (f:offset (tpms:gyroid) 0.5d0) #(100 100 100)))
           (f::sdf-lambda* (point) (f:scale (f:offset (tpms:gyroid) 0.5d0) #(100 100 100)))
           (f::sdf-lambda* (point) (f:scale (f:offset (tpms:gyroid) 0.5d0) #(100 100 100)))
           (f::sdf-lambda* (point) (f:scale (f:offset (tpms:gyroid) 0.5d0) #(100 100 100)))))))

#+(or)
(progn
  (flet ((mesh-to-png (filename &optional (color-cells t) (camera nil #+(or) '(:position #(-80 -350 240))))
           (let ((pathname (pathname-utils:parse-unix-namestring filename)))
             (f3d:render pathname
                         :output (ensure-pathname-type pathname "png")
                         :show-background nil
                         :up-direction :+z
                         :color (if color-cells :cells :solid)
                         :show-color-bar color-cells
                         :camera camera
                         :enable-ambient-occlusion t
                         :enable-tone-mapping t
                         :window-resolution #(800 800)))))
    (mesh-to-png "/tmp/cesogen/many-combinations-50/direct-6.vtk")
    (mesh-to-png "/tmp/cesogen/many-combinations-50/sequential-2.vtk")
    (mesh-to-png "/tmp/cesogen/many-combinations-50/sequential-3.vtk")
    (mesh-to-png "/tmp/cesogen/many-combinations-50/sequential-4.vtk")
    (mesh-to-png "/tmp/cesogen/many-combinations-50/sequential-5.vtk")
    (mesh-to-png "/tmp/cesogen/many-combinations-50/repeat-1.vtk")
    (mesh-to-png "/tmp/cesogen/many-combinations-50/repeat-2.vtk")
    (mesh-to-png "/tmp/cesogen/many-combinations-50/repeat-3.vtk")
    (mesh-to-png "/tmp/cesogen/many-combinations-50/repeat-4.vtk")))

#+(or) (asdf:load-systems "tar" "tar/create")
#+(or)
(defun create-archive (archive-path files)
  (tar:with-open-archive (a archive-path :direction :output :if-exists :supersede)
    (tar-create:create-archive a files)))
#+(or)
(let ((*default-pathname-defaults* (pathname-utils:parse-unix-namestring "/tmp/cesogen/")))
  (create-archive "many-combinations-50.tar.gz"
                  '("many-combinations-50/direct-6.png"
                    "many-combinations-50/sequential-2.png"
                    "many-combinations-50/sequential-3.png"
                    "many-combinations-50/sequential-4.png"
                    "many-combinations-50/sequential-5.png"
                    "many-combinations-50/repeat-1.png"
                    "many-combinations-50/repeat-2.png"
                    "many-combinations-50/repeat-3.png"
                    "many-combinations-50/repeat-4.png")))

;;;** Debugging SDF combinations

(defvar *bunny-ball* (f::sdf-lambda* (point) (f:move (f:offset (f:ball) 70d0) #(-60d0 0d0 100d0))))
(defvar *bunny-gyroid* (f::sdf-lambda* (point) (f:scale (f:offset (tpms:gyroid) 0.5d0) #(100 100 100))))
(defvar *bunny-p-surface* (f::sdf-lambda* (point) (f:scale (f:offset (tpms:p-surface) 0.3d0) #(25 25 25))))

;;;* Example figures

#+(or)
(asdf:load-system "serapeum")
#+(or)
(dolist (tpms-kind '(:gyroid
                     :d-surface
                     :p-surface
                     :iwp-surface
                     :neovius
                     :cy-surface
                     :lidinoid
                     :octo-surface
                     :frd-surface))
  (let ((camera-position #(7.5d0 5.5d0 4.5d0))
        (isovalue (case tpms-kind
                    ((:iwp-surface :lidinoid :frd-surface) 0.65d0)
                    (:octo-surface 0.1d0)
                    (t 0.35d0)))
        (grid #(-1 -1 -1 1 1 1))
        (dimensions (case tpms-kind
                      ((:iwp-surface :neovius :cy-surface :lidinoid :frd-surface)
                       #(85 85 85))
                      (t #(60 60 60))))
        (tpms-name (serapeum:drop-suffix "-surface"
                                         (string-downcase (string tpms-kind))))
        (tpms-fun (fdefinition (find-symbol (symbol-name tpms-kind) '#:cesogen/tpms)))
        (*default-pathname-defaults* (asdf:system-relative-pathname
                                      "cesogen" "papers/cesogen/fig/showcase/")))
    (ensure-directories-exist *default-pathname-defaults*)
    (let ((pathname (uiop:merge-pathnames* (format nil "endo-~A.ply" tpms-name))))
      (serdes:serialize (contour:contour (mesh:make-uniform-mesh grid :dimensions dimensions)
                                         (f::sdf-lambda* (point) (f:offset ((tpms-fun)) isovalue)))
                        pathname)
      (f3d:render pathname
                  :output (ensure-pathname-type pathname "png")
                  :show-background nil
                  :up-direction :+z
                  :window-resolution #(800 800)
                  :camera (list :position camera-position)
                  :enable-ambient-occlusion t
                  :enable-tone-mapping t))
    (let ((pathname (uiop:merge-pathnames* (format nil "shell-~A.ply" tpms-name))))
      (serdes:serialize (contour:contour (mesh:make-uniform-mesh grid :dimensions dimensions)
                                         (f::sdf-lambda* (point) (f:shell ((tpms-fun)) (() (* 2 isovalue)))))
                        pathname)
      (f3d:render pathname
                  :output (ensure-pathname-type pathname "png")
                  :show-background nil
                  :up-direction :+z
                  :window-resolution #(800 800)
                  :camera (list :position camera-position)
                  :enable-ambient-occlusion t
                  :enable-tone-mapping t))))

;; armadillo-realtime 16.859882s
;; armadillo-realtime 31.783773s
#+(or)
(progn
  (cesogen/examples:download-armadillo)
  (let ((*default-pathname-defaults* (asdf:system-relative-pathname "cesogen" "papers/cesogen/fig/"))
        (tpms #'cesogen/tpms:octo-surface))
    (ensure-directories-exist *default-pathname-defaults*)
    (loop for samples in (list (expt 90 3) (expt 120 3))
          for scale in (list 15 7.5d0)
          for pathname in (list (uiop:merge-pathnames* "octo-armadillo-15.ply")
                                (uiop:merge-pathnames* "octo-armadillo-7p5.ply"))
          for for-pathname in (list (uiop:merge-pathnames* "octo-for-armadillo-15.ply")
                                    (uiop:merge-pathnames* "octo-for-armadillo-7p5.ply"))
          do (let* ((real0 (get-internal-real-time))
                    (mesh (serdes:deserialize (cesogen/examples:download-armadillo)))
                    (mesh-sdf (proximity:distance-function mesh))
                    (bounds (cesogen/mesh:bounds mesh))
                    (grid (mesh:make-uniform-mesh bounds :dimensions (cesogen/cli::distribute-samples samples bounds))))
               (serdes:serialize (float-features:with-float-traps-masked (:overflow :invalid)
                                   (contour:contour grid (f::sdf-lambda* (point)
                                                           (f:intersection (f:scale ((tpms)) scale) ((mesh-sdf))))))
                                 pathname)
               (format t "armadillo-realtime ~,6Fs~%" (/ (- (get-internal-real-time) real0)
                                                         internal-time-units-per-second)))
             (f3d:render pathname
                         :output (ensure-pathname-type pathname "png")
                         :show-background nil
                         :window-resolution #(800 800)
                         :camera (list :position #(-200d0 100d0 -400d0))
                         :enable-ambient-occlusion t
                         :enable-tone-mapping t)
          #+(or)
            (progn
              (serdes:serialize (float-features:with-float-traps-masked (:overflow :invalid)
                                  (contour:contour grid (f::sdf-lambda* (point)
                                                          (f:scale ((tpms)) scale))))
                                for-pathname)
              (f3d:render for-pathname
                          :output (ensure-pathname-type for-pathname "png")
                          :show-background nil
                          :window-resolution #(800 800)
                          :camera (list :position #(-200d0 100d0 -400d0))
                          :enable-ambient-occlusion t
                          :enable-tone-mapping t)))
    (f3d:render (cesogen/examples:download-armadillo)
                :output (uiop:merge-pathnames* "armadillo.png")
                :show-background nil
                :window-resolution #(800 800)
                :camera (list :position #(-200d0 100d0 -400d0))
                :enable-ambient-occlusion t
                :enable-tone-mapping t)))

;; bunny-realtime 1.882987s
;; bunny-realtime 4.416969s
#+(or)
(progn
  (cesogen/examples:download-bunny)
  (let ((*default-pathname-defaults* (asdf:system-relative-pathname "cesogen" "papers/cesogen/fig/"))
        (tpms #'cesogen/tpms:neovius))
    (ensure-directories-exist *default-pathname-defaults*)
    (loop for samples in (list (expt 90 3) (expt 120 3))
          for scale in (list 15 7.5d0)
          for pathname in (list (uiop:merge-pathnames* "neovius-bunny-15.ply")
                                (uiop:merge-pathnames* "neovius-bunny-7p5.ply"))
          for for-pathname in (list (uiop:merge-pathnames* "neovius-for-bunny-15.ply")
                                    (uiop:merge-pathnames* "neovius-for-bunny-7p5.ply"))
          do (let* ((real0 (get-internal-real-time))
                    (mesh (serdes:deserialize (cesogen/examples:download-bunny)))
                    (mesh-sdf (proximity:distance-function mesh))
                    (bounds (cesogen/mesh:bounds mesh))
                    (grid (mesh:make-uniform-mesh bounds :dimensions (cesogen/cli::distribute-samples samples bounds))))
               (serdes:serialize (float-features:with-float-traps-masked (:overflow :invalid)
                                   (contour:contour grid (f::sdf-lambda* (point)
                                                           (f:intersection (f:scale ((tpms)) scale) ((mesh-sdf))))))
                                 pathname)
               (format t "bunny-realtime ~,6Fs~%" (/ (- (get-internal-real-time) real0)
                                                     internal-time-units-per-second)))
             (f3d:render pathname
                         :output (ensure-pathname-type pathname "png")
                         :show-background nil
                         :up-direction :+z
                         :window-resolution #(800 800)
                         :camera (list :position #(-200d0 -500d0 300d0))
                         :enable-ambient-occlusion t
                         :enable-tone-mapping t)
          #+(or)
            (progn
              (serdes:serialize (float-features:with-float-traps-masked (:overflow :invalid)
                                  (contour:contour grid (f::sdf-lambda* (point)
                                                          (f:scale ((tpms)) scale))))
                                for-pathname)
              (f3d:render for-pathname
                          :output (ensure-pathname-type for-pathname "png")
                          :show-background nil
                          :up-direction :+z
                          :window-resolution #(800 800)
                          :camera (list :position #(-200d0 -500d0 300d0))
                          :enable-ambient-occlusion t
                          :enable-tone-mapping t)))
    (f3d:render (cesogen/examples:download-bunny)
                :output (uiop:merge-pathnames* "bunny.png")
                :show-background nil
                :up-direction :+z
                :window-resolution #(800 800)
                :camera (list :position #(-200d0 -500d0 300d0))
                :enable-ambient-occlusion t
                :enable-tone-mapping t)))

#+(or)
(progn
  (let ((*default-pathname-defaults* #P"/home/paul/polymtl/phd/cellul-solid-gener-results/data/filling/")
        (tpms #'cesogen/tpms:octo-surface))
    (ensure-directories-exist *default-pathname-defaults*)
    (loop for samples in (list (expt 80 3) (expt 120 3))
          for scale in (list 9d-3 3d-3)
          for pathname in (list (uiop:merge-pathnames* "acorn-octo-9e-3.ply")
                                (uiop:merge-pathnames* "acorn-octo-3e-3.ply"))
          for for-pathname in (list (uiop:merge-pathnames* "octo-9e-3.ply")
                                    (uiop:merge-pathnames* "octo-3e-3.ply"))
          do (let* ((real0 (get-internal-real-time))
                    (mesh (serdes:deserialize (uiop:merge-pathnames* "acorn.obj")))
                    (mesh-sdf (proximity:distance-function mesh))
                    (bounds (cesogen/mesh:bounds mesh))
                    (grid (mesh:make-uniform-mesh bounds :dimensions (cesogen/cli::distribute-samples samples bounds))))
               (serdes:serialize (float-features:with-float-traps-masked (:overflow :invalid)
                                   (contour:contour grid (f::sdf-lambda* (point)
                                                           (f:intersection (f:scale ((tpms)) scale) ((mesh-sdf))))))
                                 pathname)
               (format t "acorn-realtime ~,6Fs~%" (/ (- (get-internal-real-time) real0)
                                                     internal-time-units-per-second)))
             (f3d:render pathname
                         :output (ensure-pathname-type pathname "png")
                         :show-background nil
                         :window-resolution #(800 800)
                         :camera (list :position #(0.05d0 0.05d0 0.1d0))
                         :enable-ambient-occlusion t
                         :enable-tone-mapping t)
          #+(or)
            (progn
              (serdes:serialize (float-features:with-float-traps-masked (:overflow :invalid)
                                  (contour:contour grid (f::sdf-lambda* (point)
                                                          (f:scale ((tpms)) scale))))
                                for-pathname)
              (f3d:render for-pathname
                          :output (ensure-pathname-type for-pathname "png")
                          :show-background nil
                          :window-resolution #(800 800)
                          :camera (list :position #(0.05d0 0.05d0 0.1d0))
                          :enable-ambient-occlusion t
                          :enable-tone-mapping t)))
    (f3d:render (uiop:merge-pathnames* "acorn.obj")
                :output (uiop:merge-pathnames* "acorn.png")
                :show-background nil
                :window-resolution #(800 800)
                :camera (list :position #(0.05d0 0.05d0 0.1d0))
                :enable-ambient-occlusion t
                :enable-tone-mapping t)))

#+(or)
(progn
  (let ((*default-pathname-defaults* #P"/home/paul/polymtl/phd/cellul-solid-gener-results/data/filling/")
        (tpms #'cesogen/tpms:neovius))
    (ensure-directories-exist *default-pathname-defaults*)
    (loop for samples in (list (expt 80 3) (expt 120 3))
          for scale in (list 6.5d-2 3d-2)
          for pathname in (list (uiop:merge-pathnames* "baluster-neovius-6p5e-2.ply")
                                (uiop:merge-pathnames* "baluster-neovius-3e-2.ply"))
          for for-pathname in (list (uiop:merge-pathnames* "neovius-6p5e-2.ply")
                                    (uiop:merge-pathnames* "neovius-3e-2.ply"))
          do (let* ((real0 (get-internal-real-time))
                    (mesh (serdes:deserialize (uiop:merge-pathnames* "baluster.obj")))
                    (mesh-sdf (proximity:distance-function mesh))
                    (bounds (cesogen/mesh:bounds mesh))
                    (grid (mesh:make-uniform-mesh bounds :dimensions (cesogen/cli::distribute-samples samples bounds))))
               (serdes:serialize (float-features:with-float-traps-masked (:overflow :invalid)
                                   (contour:contour grid (f::sdf-lambda* (point)
                                                           (f:intersection (f:scale ((tpms)) scale) ((mesh-sdf))))))
                                 pathname)
               (format t "baluster-realtime ~,6Fs~%" (/ (- (get-internal-real-time) real0)
                                                        internal-time-units-per-second)))
             (f3d:render pathname
                         :output (ensure-pathname-type pathname "png")
                         :show-background nil
                         :window-resolution #(800 800)
                         :camera (list :position #(0.5d0 0.5d0 0.75d0))
                         :enable-ambient-occlusion t
                         :enable-tone-mapping t)
          #+(or)
            (progn
              (serdes:serialize (float-features:with-float-traps-masked (:overflow :invalid)
                                  (contour:contour grid (f::sdf-lambda* (point)
                                                          (f:scale ((tpms)) scale))))
                                for-pathname)
              (f3d:render for-pathname
                          :output (ensure-pathname-type for-pathname "png")
                          :show-background nil
                          :window-resolution #(800 800)
                          :camera (list :position #(0.5d0 0.5d0 0.75d0))
                          :enable-ambient-occlusion t
                          :enable-tone-mapping t)))
    (f3d:render (uiop:merge-pathnames* "baluster.obj")
                :output (uiop:merge-pathnames* "baluster.png")
                :show-background nil
                :window-resolution #(800 800)
                :camera (list :position #(0.5d0 0.5d0 0.75d0))
                :enable-ambient-occlusion t
                :enable-tone-mapping t)))

#+(or)
(let ((*default-pathname-defaults* (asdf:system-relative-pathname "cesogen" "paper-results/plots/20250125/")))
  (loop for i in '(1 3 6)
        do (f3d:render (uiop:merge-pathnames* (format nil "k~D-s0p05-n100.ply" i))
                       :output (uiop:merge-pathnames* (format nil "k~D-s0p05-n100-mesh.png" i))
                       :show-background nil
                       :up-direction :+z
                       :window-resolution #(800 800)
                       :camera (list :position #(7.5d0 5.5d0 4.5d0))
                       :enable-ambient-occlusion t
                       :enable-tone-mapping t)))

#+(or)
(let ((*default-pathname-defaults* (asdf:system-relative-pathname "cesogen" "paper-results/data/20250402/")))
  (loop for name in '("gyroid" "iwp-surface" "frd-surface")
        do (f3d:render (uiop:merge-pathnames* (format nil "~A.ply" name))
                       :output (uiop:merge-pathnames* (format nil "~A-mesh.png" name))
                       :show-background nil
                       :up-direction :+z
                       :window-resolution #(800 800)
                       :camera (list :position #(7.5d0 5.5d0 4.5d0))
                       :enable-ambient-occlusion t
                       :enable-tone-mapping t)))

#+(or)
(let* ((*default-pathname-defaults* (asdf:system-relative-pathname "cesogen" "paper-results/data/20250402/"))
       (pathname (uiop:merge-pathnames* "hourglass.ply")))
  (serdes:serialize
   (cesogen:contour
    (cesogen:make-uniform-mesh #(-1d0 -1d0 -1d0 1d0 1d0 1d0) :dimensions (vector 40 40 40))
    (cesogen/fields::sdf-lambda* (point)
      (cesogen:intersection
       (cesogen:box)
       (cesogen:complement
        (cesogen:orient
         (cesogen:scale
          (cesogen:union
           (cesogen:move (cesogen:cylinder) #(0d0 -2d0 0d0))
           (cesogen:move (cesogen:cylinder) #(0d0 2d0 0d0)))
          1/2)
         #(1 0 0))))))
   pathname)
  (f3d:render pathname
              :output (ensure-pathname-type pathname "png")
              :show-background nil
              :up-direction :+z
              :window-resolution #(800 800)
              :camera (list :position #(7.5d0 5.5d0 4.5d0))
              :enable-ambient-occlusion t
              :enable-tone-mapping t))

;;;* Results

;;; When closing an otherwise open SDF, the values are really large,
;;; because I put most-positive-double-float.
;;; That will be tricky.
;;;
;;; Wait, is this an issue?

;;;* Scratchpad

;;; Ok, so I want a function which will generate.
;;; each individual combination.
;;; With the cameras.
