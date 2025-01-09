;; * gui.lisp — Graphical user interface for Cesogen
;;
;; SPDX-FileCopyrightText: Copyright (c) 2023-2024 Paul A. Patience <paul@apatience.com>
;; SPDX-License-Identifier: MIT

;; * Package definition

(uiop:define-package #:cesogen/gui
  (:use #:common-lisp)
  (:local-nicknames
   (#:alloy #:org.shirakumo.alloy)
   (#:glfw #:org.shirakumo.alloy.renderers.glfw)
   (#:windowing #:org.shirakumo.alloy.windowing))
  (:import-from #:ltk)
  (:import-from #:cesogen)
  (:import-from #:bt2))
(in-package #:cesogen/gui)

;;; Maybe put date only 2024 if I remove everything that was from Isorfgen's GUI.

(defvar *cellular-solid* :gyroid)

;; Wall thickness
(defvar *isovalue1* 1/4)
(defvar *strut-radius* 1/10)            ; FIXME Should be a ratio, otherwise cannot use scale widget.

;; Number of cells per unit length
(defvar *cell-number-x* 1)
(defvar *cell-number-y* 1)
(defvar *cell-number-z* 1)

;; Background mesh
(defvar *background-mesh* :box)
(defvar *background-mesh-path* nil)
(defvar *grid-dimension-x* 30)
(defvar *grid-dimension-y* 30)
(defvar *grid-dimension-z* 30)

(defvar *bounding-box-x0* 0)
(defvar *bounding-box-y0* 0)
(defvar *bounding-box-z0* 0)

(defvar *bounding-box-x1* 1)
(defvar *bounding-box-y1* 1)
(defvar *bounding-box-z1* 1)

(defclass parameter ()
  ((%label :accessor label)
   (%entry :accessor entry)
   (%scale :accessor scale)))

(defmethod initialize-instance :after ((parameter parameter) &key (frame (error "FRAME is required."))
                                                               (frame-width (error "FRAME-WIDTH is required."))
                                                               (name "parameter")
                                                               (default-value 0)
                                                               (range '(0 1 10)))
  (uiop:with-safe-io-syntax ()

    (setf (label parameter) (make-instance 'ltk:label :master frame :text name)
          (entry parameter) (make-instance 'ltk:entry
                                           :master frame
                                           :width frame-width
                                           :text (princ-to-string default-value)
                                           :validate :key))
    (destructuring-bind (from to length) range
      (setf (scale parameter) (make-instance
                               'ltk:scale
                               :master frame
                               :from from :to to :length length
                               :command (lambda (v) (setf (ltk:text (entry parameter)) v)))
            (ltk:value (scale parameter)) default-value))))

(defun generate (kind isovalue scale spacing)
  (cesogen:contour
   ;; XXX: For some reason, running it directly in the lambda is super slow.
   ;; Oh, I guess because it has to recompile the function each time.
   (cesogen:make-uniform-mesh #(-1 -1 -1 1 1 1) :spacing (make-array 3 :initial-element spacing))
   (if (uiop:string-prefix-p "SHELL-" (symbol-name kind))
       (cesogen:make-sdf (cesogen:scale
                          (cesogen:shell
                           (cesogen:identity (fdefinition (intern (subseq (symbol-name kind) 6) '#:cesogen)))
                           (* 2 (abs isovalue)))
                          (make-array 3 :initial-element scale)))
       (cesogen:make-sdf (cesogen:scale
                          (cesogen:dilate
                           (cesogen:identity (fdefinition (intern (symbol-name kind) '#:cesogen)))
                           isovalue)
                          (make-array 3 :initial-element scale))))))

;; FIXME Shared isovalue can be negative, but then the positive-only
;; ones need to stay positive.
(defun run ()
  (let ((*read-default-float-format* 'double-float))
    (ltk:with-ltk ()
      (ltk:wm-title ltk:*tk* "Cesogen")
      (let* ((cellular-solid-kind (make-instance 'ltk:combobox
                                                 :values '("gyroid"
                                                           "d-surface"
                                                           "p-surface"
                                                           "iwp-surface"
                                                           "neovius"
                                                           "cy-surface"
                                                           "lidinoid"
                                                           "octo-surface"
                                                           "frd-surface"
                                                           "s-surface"
                                                           "p+cp-surface"
                                                           "split-p"
                                                           "f-surface"
                                                           "cd-surface"
                                                           "gp-surface"
                                                           "gp2-surface"
                                                           "dp-surface"
                                                           "k-surface"
                                                           "cs-surface"
                                                           "y-surface"
                                                           "pmy-surface"
                                                           "cpmy-surface"
                                                           "c-i2-y**-surface"
                                                           "w-surface"
                                                           "q*-surface"
                                                           "cg-surface"
                                                           "slotted-p")
                                                 :text "gyroid"
                                                 ;; :state :readonly
                                                 )) ; FIXME Scrollbar if too long?
             (wall-thickness-frame (make-instance 'ltk:frame))

             (isovalue-label (make-instance 'ltk:label :master wall-thickness-frame :text "Isovalue"))
             (isovalue-entry (make-instance 'ltk:entry :master wall-thickness-frame :width 10 :text "0"
                                                       :validate :key))
             (isovalue-scale (make-instance 'ltk:scale :master wall-thickness-frame
                                                       :from -1.5d0 :to 1.5d0 :length 150
                                                       ;; With this, the updates lag behind the generation.
                                                       ;; Maybe the communication with LTK is too slow?
                                                       ;; Also, without this it is still working lol.
                                                       ;; :command (lambda (v) (setf (ltk:text isovalue-entry) v))
                                                       ))

             (scale-label (make-instance 'ltk:label :master wall-thickness-frame :text "Scale"))
             (scale-entry (make-instance 'ltk:entry :master wall-thickness-frame :width 10 :text "1"
                                                    :validate :key))
             (scale-scale (make-instance 'ltk:scale :master wall-thickness-frame
                                                    :from 0 :to 10 :length 150
                                                    ;; :command (lambda (v) (setf (ltk:text scale-entry) v))
                                                    ))
             (dimensions (make-instance 'parameter
                                        :name "Dimensions"
                                        :frame wall-thickness-frame
                                        :frame-width 10
                                        :default-value 26
                                        :range '(1 200 150)))

             (b (make-instance 'ltk:button :master nil
                                           :text "Generate isosurface"
                                           :command (lambda ()
                                                      (generate (ltk:text cellular-solid-kind) (ltk:value isovalue-scale) (ltk:value scale-scale) (ltk:value (scale dimensions)))))))
        (flet ((generate* (evt)
                 (declare (ignore evt))
                 (generate (ltk:text cellular-solid-kind) (ltk:value isovalue-scale) (ltk:value scale-scale) (ltk:value (scale dimensions)))
                 (setf (ltk:text isovalue-entry) (ltk:value isovalue-scale))
                 (setf (ltk:text scale-entry) (ltk:value scale-scale))
                 (setf (ltk:text (entry dimensions)) (ltk:value (scale dimensions)))))
          (setf (ltk:value isovalue-scale) 0)
          (setf (ltk:value scale-scale) 1) ; Likes neither rationals nor doubles

          (ltk:format-wish "~A configure -validatecommand {expr {[string is double %P] || [string equal - %P]}}" (ltk:widget-path isovalue-entry))
          (ltk:format-wish "~A configure -validatecommand {expr {[string is double %P] || [string equal - %P]}}" (ltk:widget-path scale-entry))
          ;; (ltk:format-wish "~A configure -validatecommand {expr {[string is integer %P] || [string equal - %P]}}" (ltk:widget-path dimensions-entry))

          ;; check-button

          (ltk:pack (make-instance 'ltk:label :text "Cellular solid" :font "Bold") :anchor :w)
          (ltk:pack (make-instance 'ltk:separator) :anchor :w :fill :x)
          (ltk:pack cellular-solid-kind :anchor :w)

          (ltk:pack (make-instance 'ltk:label :text "Wall thickness" :font "Bold") :anchor :w)
          (ltk:pack (make-instance 'ltk:separator) :anchor :w :fill :x)
          (ltk:pack wall-thickness-frame :anchor :w)
          (ltk:grid isovalue-label 0 0 :sticky "w")
          (ltk:grid isovalue-scale 0 1 :sticky "w" :padx 5)
          (ltk:grid isovalue-entry 0 2 :sticky "w" :padx 5)
          (ltk:grid scale-label 1 0 :sticky "w")
          (ltk:grid scale-scale 1 1 :sticky "w" :padx 5)
          (ltk:grid scale-entry 1 2 :sticky "w" :padx 5)
          (ltk:grid (label dimensions) 2 0 :sticky "w")
          (ltk:grid (scale dimensions) 2 1 :sticky "w" :padx 5)
          (ltk:grid (entry dimensions) 2 2 :sticky "w" :padx 5)

          (ltk:bind isovalue-entry "<Key>"
                    (lambda (evt) (declare (ignore evt))
                      (let ((s (ltk:text isovalue-entry)))
                        (setf (ltk:value isovalue-scale)
                              (if (or (zerop (length s)) (equal s "-"))
                                  0 s)))))
          (ltk:bind scale-entry "<Key>"
                    (lambda (evt) (declare (ignore evt))
                      (let ((s (ltk:text scale-entry)))
                        (setf (ltk:value scale-scale)
                              (if (or (zerop (length s)) (equal s "-"))
                                  0 s)))))
          (ltk:bind (entry dimensions) "<Key>"
                    (lambda (evt) (declare (ignore evt))
                      (let ((s (ltk:text (entry dimensions))))
                        (setf (ltk:value (scale dimensions))
                              (if (or (zerop (length s)) (equal s "-"))
                                  0 s)))))

          ;; (ltk:bind isovalue-scale "<ButtonPress-1>"
          ;;           (lambda (evt) (format t "evt ~A~%" evt)))
          (ltk:bind cellular-solid-kind "<<ComboboxSelected>>" #'generate*)

          ;; FIXME It seems to be applying this to the other scales too.
          (ltk:bind isovalue-scale "<B1-Motion>" #'generate*)
          (ltk:bind isovalue-scale "<ButtonRelease-1>" #'generate*)

          (ltk:bind scale-scale "<B1-Motion>" #'generate*)
          (ltk:bind scale-scale "<ButtonRelease-1>" #'generate*)

          (ltk:bind (scale dimensions) "<B1-Motion>" #'generate*)
          (ltk:bind (scale dimensions) "<ButtonRelease-1>" #'generate*)

          (ltk:pack b :side :right))))))

#+(or)
(run)

(defparameter *cellular-solid-kinds* '(:gyroid
                                       :d-surface
                                       :p-surface
                                       :iwp-surface
                                       :neovius
                                       :cy-surface
                                       :lidinoid
                                       :octo-surface
                                       :frd-surface
                                       :s-surface
                                       :p+cp-surface
                                       :split-p
                                       :f-surface
                                       :cd-surface
                                       :gp-surface
                                       :gp2-surface
                                       :dp-surface
                                       :k-surface
                                       :cs-surface
                                       :y-surface
                                       :pmy-surface
                                       :cpmy-surface
                                       :c-i2-y**-surface
                                       :w-surface
                                       :q*-surface
                                       :cg-surface
                                       :slotted-p
                                       :shell-gyroid
                                       :shell-d-surface
                                       :shell-p-surface
                                       :shell-iwp-surface
                                       :shell-neovius
                                       :shell-cy-surface
                                       :shell-lidinoid
                                       :shell-octo-surface
                                       :shell-frd-surface
                                       :shell-s-surface
                                       :shell-p+cp-surface
                                       :shell-split-p
                                       :shell-f-surface
                                       :shell-cd-surface
                                       :shell-gp-surface
                                       :shell-gp2-surface
                                       :shell-dp-surface
                                       :shell-k-surface
                                       :shell-cs-surface
                                       :shell-y-surface
                                       :shell-pmy-surface
                                       :shell-cpmy-surface
                                       :shell-c-i2-y**-surface
                                       :shell-w-surface
                                       :shell-q*-surface
                                       :shell-cg-surface
                                       :shell-slotted-p))

(defclass screen (glfw:screen) ())

;;; TODO: Better way to do this? Ask Shinmera.
;;; TODO: Make the label an editable text box.
(defclass labeled-ranged-slider (alloy:ranged-slider)
  ((%label :accessor label)
   (%label-prefix :initarg :label-prefix :reader label-prefix)
   (%label-value-transform :initarg :label-value-transform :reader label-value-transform))
  (:default-initargs
   :label-value-transform #'identity))

(defmethod initialize-instance :after ((slider labeled-ranged-slider) &key label-prefix label-value-transform)
  (setf (label slider) (make-instance 'alloy:label* :value
                                      (format nil "~A: ~A" label-prefix (funcall label-value-transform (alloy:value slider))))))

;;; TODO: Put it into a horizontal-linear-layout.
(defmethod alloy:enter :before ((slider labeled-ranged-slider) (layout alloy:layout-element) &key)
  (alloy:enter (label slider) layout))

(defmethod (setf alloy:value) :after (value (slider labeled-ranged-slider))
  (setf (alloy:value (label slider)) (format nil "~A: ~A" (label-prefix slider) (funcall (label-value-transform slider) value))))

(defclass parameter (labeled-ranged-slider)
  ((%notifier :initarg :notifier :reader notifier)))

(defmethod initialize-instance :after ((parameter parameter) &key &allow-other-keys)
  (alloy:on alloy:value (value parameter)
    (declare (ignore value))
    (bt2:condition-notify (notifier parameter))))

(defclass generator ()
  ((%window :accessor window)
   (%kind :initarg :kind :accessor kind)
   (%isovalue :initarg :isovalue :accessor isovalue)
   (%scale :initarg :scale :accessor scale)
   (%spacing :initarg :spacing :accessor spacing)
   (%done :accessor done :initform nil)
   (%thread :accessor thread)
   (%notifier :reader notifier :initform (bt2:make-condition-variable))
   (%lock :reader lock :initform (bt2:make-lock)))
  (:default-initargs
   :kind :gyroid
   :isovalue 0f0
   :scale (log 1f0)
   :spacing (log 5f-2)))

(defmethod initialize-instance :after ((generator generator) &key screen)
  (setf (window generator) (windowing:make-window screen :min-size (alloy:px-size 400 600)))
  (let* ((focus (make-instance 'alloy:focus-list :focus-parent (window generator)))
         (layout (make-instance 'alloy:vertical-linear-layout :layout-parent (window generator)))
         (combo (alloy:represent (kind generator) 'alloy:combo-set :value-set *cellular-solid-kinds*))
         (isovalue (alloy:represent (isovalue generator) 'parameter
                                    :label-prefix "Isovalue"
                                    :range '(-3f0 . 3f0)
                                    :notifier (notifier generator)))
         (scale (alloy:represent (scale generator) 'parameter
                                 :label-prefix "Scale"
                                 :label-value-transform #'exp
                                 :range (cons (log 1f-2) (log 10f0))
                                 :notifier (notifier generator)))
         (spacing (alloy:represent (spacing generator) 'parameter
                                   :label-prefix "Spacing"
                                   :label-value-transform #'exp
                                   :range (cons (log 1f-2) (log 1f0))
                                   :notifier (notifier generator)))

         (solid-fraction (make-instance 'alloy:label* :value "Solid fraction: N/A"))

         ;; TODO: Centered, so it moves when multiline error.
         (error-label (make-instance 'alloy:label* :value "Error: none" :ideal-size (alloy:size 50 50)))

         (button (alloy:represent "Generate" 'alloy:button)))
    (flet ((generate* (kind isovalue scale spacing)
             (handler-case
                 (let ((mesh (generate kind isovalue scale spacing)))
                   (setf (alloy:value solid-fraction) (format nil "Solid fraction: ~A"
                                                              (float (/ (cesogen:volume mesh) 8) 1f0))
                         (alloy:value error-label) "Error: none")
                   (cesogen:serialize mesh #P"/tmp/out.ply")
                   (multiple-value-bind (out err code)
                       (uiop:run-program (list "xdotool" "search" "--name" "f3d" "key" "Up")
                                         :ignore-error-status t )
                     (declare (ignore out err))
                     (unless (zerop code)
                       (uiop:launch-program (list "f3d" "/tmp/out.ply"))
                       (loop repeat 10
                             until (zerop (nth-value 2 (uiop:run-program
                                                        (list "xdotool" "search" "--name" "f3d" "key" "Up")
                                                        :ignore-error-status t)))
                             do (sleep 1/6)))))
               ;; TODO: Allow copying (see alloy:copy-event).
               (error (e)
                 (setf (alloy:value solid-fraction) "Solid fraction: N/A"
                       (alloy:value error-label) (format nil "Error: ~A" e))))))

      (alloy:enter (make-instance 'alloy:label* :value "Kind:") layout)
      (alloy:enter combo layout)
      (alloy:enter isovalue layout)
      (alloy:enter scale layout)
      (alloy:enter spacing layout)
      (alloy:enter solid-fraction layout)
      (alloy:enter button layout)
      (alloy:enter error-label layout)

      (alloy:enter combo focus)
      (alloy:enter isovalue focus)
      (alloy:enter scale focus)
      (alloy:enter spacing focus)
      (alloy:enter button focus)

      (alloy:on alloy:value (value combo)
        (declare (ignore value))
        (bt2:condition-notify (notifier generator)))
      (alloy:on alloy:activate (button)
        (bt2:with-lock-held ((lock generator))
          (generate* (kind generator)
                     (isovalue generator)
                     (exp (scale generator))
                     (exp (spacing generator)))))

      (setf (thread generator)
            (bt2:make-thread (lambda ()
                               (let ((last-kind (kind generator))
                                     (last-isovalue (isovalue generator))
                                     (last-scale (scale generator))
                                     (last-spacing (spacing generator))
                                     (*read-default-float-format* 'single-float))
                                 (block generation
                                   (loop
                                     (bt2:with-lock-held ((lock generator))
                                       (loop until (or (not (eq (kind generator) last-kind))
                                                       (/= (isovalue generator) last-isovalue)
                                                       (/= (scale generator) last-scale)
                                                       (/= (spacing generator) last-spacing)
                                                       (done generator))
                                             do (bt2:condition-wait (notifier generator) (lock generator)))
                                       (when (done generator)
                                         (return-from generation nil))
                                       (setf last-kind (kind generator)
                                             last-isovalue (isovalue generator)
                                             last-scale (scale generator)
                                             last-spacing (spacing generator))
                                       (generate* (kind generator)
                                                  (isovalue generator)
                                                  (exp (scale generator))
                                                  (exp (spacing generator))))))))
                             :name "Mesh generator")))))

(defmethod quit ((generator generator))
  (setf (done generator) t)
  (bt2:condition-notify (notifier generator))
  (bt2:join-thread (thread generator)))

;;; TODO: Add a quit mechanism.
;;; TODO: Could compare interface with rufus.
;;;
;;; TODO: Checkbox for live updates.
;;; TODO: Bah, I could add shell versions.
(defun entry-point ()
  (let ((generator nil))
    (glfw:with-screen (screen 'screen :base-scale 1.5f0)
      (setf generator (make-instance 'generator :screen screen)))
    (unless (null generator)
      (quit generator))))

#+(or)
(entry-point)
