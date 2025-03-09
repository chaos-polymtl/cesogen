;;;; fields.lisp — Signed distance fields
;;;;
;;;; SPDX-FileCopyrightText: Copyright (c) 2022-2023, 2025 Paul A. Patience <paul@apatience.com>
;;;; SPDX-License-Identifier: MIT

;;;* Package definition

(uiop:define-package #:cesogen/fields
  (:documentation "Signed distance fields.
See @CESOGEN-FIELDS.")
  (:use #:common-lisp)
  (:local-nicknames (#:mesh #:cesogen/mesh)
                    (#:proximity #:cesogen/proximity)
                    (#:serdes #:cesogen/serdes)
                    (#:a #:alexandria))
  (:import-from #:introspect-environment)
  (:import-from #:mgl-pax #:defsection #:section #:macro)
  (:shadow #:identity #:union #:intersection #:complement))
(in-package #:cesogen/fields)

;;;* Documentation

;;; The following resources describe many triply periodic (and other)
;;; minimal surfaces:
;;;
;;; - http://facstaff.susqu.edu/brakke/evolver/examples/periodic/periodic.html
;;; - https://minimalsurfaces.blog/
;;;
;;; Also, the API of this package is partially inspired by
;;; https://github.com/fogleman/sdf, and some of the operations are
;;; implemented in the same way, particularly scale, which I was getting
;;; wrong with the final factor.
;;; The naming of some functions are also inspired by
;;; https://curv3d.org/ (see https://curv3d.org/cheatsheet/) and
;;; https://bauble.studio/ (see https://bauble.studio/help/).
;;;
;;; Formulas and code for SDFs (both MIT licensed):
;;;
;;; - <http://mercury.sexy/hg_sdf/>
;;; - <https://iquilezles.org/articles/distfunctions/>

(defsection @cesogen-fields (:title "Signed distance fields")
  "These are actually signed distance bounds."
  (@primitive-shapes section)
  (@tpms-lattices section)
  (@operations section))

;;;* Implementation
;;;** Macros (from old sidifun/macros)
;;; TODO Move elsewhere?

(defconstant +tau+ (* 2 pi)
  "Circle constant τ (equal to 2π).")

(eval-when (:compile-toplevel :load-toplevel :execute)
  (defun vector-element-type (v &optional env)
    "Return the element type of vector V.
It is determined from the declared type of V.
If V is not a symbol, or if its element type cannot be determined,
return NIL."
    (unless (symbolp v)
      (return-from vector-element-type nil))
    (let ((type #+clasp nil
                #-clasp (introspect-environment:variable-type v env)))
      (when (or (null type) (eq type t))
        (return-from vector-element-type nil))
      (assert (subtypep type 'vector))
      (if (not (listp type)) nil
          (let ((element-type (second type)))
            (if (or (null element-type)
                    (eq element-type '*))
                nil
                element-type)))))

  (defun concrete-float-type-p (type)
    "Return the strict subtype of FLOAT that TYPE is.
The type is returned without interval designators.
If TYPE is not a strict subtype of FLOAT, return NIL."
    (and (subtypep type 'float)
         (let ((type (if (listp type) (first type) type)))
           (case type
             ((short-float single-float double-float long-float) type)
             (t nil)))))

  (defun concrete-complex-float-type-p (type)
    "Return the strict subtype of (COMPLEX FLOAT) that TYPE is.
The type is returned without interval designators.
If TYPE is not a strict subtype of (COMPLEX FLOAT), return NIL."
    (and (subtypep type '(complex float))
         (let ((type (concrete-float-type-p (second type))))
           (if type `(complex ,type) nil))))

  ;; For converting values before calling irrational and transcendental
  ;; functions, to ensure the functions return floats and not rationals.
  ;;
  ;; See <https://www.cs.cmu.edu/Groups/AI/html/cltl/clm/node126.html>
  ;; and <https://novaspec.org/cl/12_1_Number_Concepts#sec_12_1_3_3>.
  (defun irrationalize-number-type (type)
    "Convert subtypes of RATIONAL within TYPE to SINGLE-FLOAT."
    (cond
      ((subtypep type 'complex)
       (let ((complex-part-type (and (listp type) (second type))))
         (if complex-part-type
             `(complex ,(irrationalize-number-type complex-part-type))
             type)))
      ((subtypep type 'rational) '#.(type-of (sin 1))) ; (SIN 0) could be an integer.
      ((subtypep type 'number) type)
      (t (error "~S is not a subtype of NUMBER." type)))))

(defmacro define-function-and-compiler-macro (name args &body body)
  "Define a function and its compiler macro at the same time.
The compiler macro constant-folds the call if all of its arguments are
determined to be constant."
  (multiple-value-bind (body decls docstring) (a:parse-body body :documentation t)
    `(progn
       (defun ,name (,@args)
         ,@(if (null docstring) '() `(,docstring))
         (macrolet ((,name (,@args) ,@decls ,@body))
           (,name ,@args)))
       (define-compiler-macro ,name (,@args)
         ,@decls ,@body))))

;;; HERE.
;;; May need to recheck irrationalize and its comment depending on how I
;;; implement the SDFs. and possibly vector-element-type, may need to say that it accepts only vector types.
;;; so what, parse the symbol, generate the list for it, then check if
;;; the list was already initialized.
;;; TODO Oh if irrationalize is just to not change the type, then first, I can probably
;;; just drop it, it's just for tau. and second, I can skip the complex part,
;;; since complex-double * complex is fine (or is it?).
;;; TODO When Pratt parsing is implemented, can apply it here.
;;; SIDIFUN/3D does not yet need a second arithmetic operation.
;;; FIXME Name
(eval-when (:compile-toplevel :load-toplevel :execute)
  (defun trig-var-to-expr (var x y z)
    "

```cl
(trig-var-to-expr 'sx)     ; => (SIN X)
(trig-var-to-expr 'cx)     ; => (COS X)
(trig-var-to-expr 's2x)    ; => (SIN (* 2 X))
(trig-var-to-expr 'c2x)    ; => (COS (* 2 X))
(trig-var-to-expr 'sx+y)   ; => (SIN (+ X Y))
(trig-var-to-expr 'cx-y)   ; => (COS (- X Y))
(trig-var-to-expr 's2x+y)  ; => (SIN (+ (* 2 X) Y))
(trig-var-to-expr 'cx-2y)  ; => (COS (- X (* 2 Y)))
(trig-var-to-expr 's2x+2y) ; => (SIN (+ (* 2 X) (* 2 Y)))
```"
    (let ((string (string-downcase (string var)))
          (index 0)
          (trig nil) (a nil) (u nil) (arith nil) (b nil) (v nil))
      (setf trig (ecase (char string index)
                   (#\s 'sin) (#\c 'cos)))
      (incf index)
      (when (digit-char-p (char string index))
        (multiple-value-bind (integer end)
            (parse-integer string :start index :junk-allowed t)
          (setf a integer index end)))
      (setf u (ecase (char string index)
                (#\x x) (#\y y) (#\z z)))
      (incf index)
      (when (< index (length string))
        (setf arith (ecase (char string index)
                      (#\+ '+) (#\- '-)))
        (incf index)
        (when (digit-char-p (char string index))
          (multiple-value-bind (integer end)
              (parse-integer string :start index :junk-allowed t)
            (setf b integer index end)))
        (setf v (ecase (char string index)
                  (#\x x) (#\y y) (#\z z)))
        (incf index))
      (let* ((au (if (null a) u `(* ,a ,u)))
             (bv (if (null b) v `(* ,b ,v)))
             (au+bv (if (null arith) au `(,arith ,au ,bv))))
        `(,trig ,au+bv)))))

(defmacro with-trig ((point &rest vars) &body body &environment env)
  "Bind the results of trigonometric operations.
X, Y and Z are specified in turns.
SIN-X, SIN-Y, SIN-Z, etc., are symbols that name variables to which the
results of the corresponding trigonometric operations are bound.
If they're missing or NIL, the operations are skipped."
  ;; If the point is constant, SBCL does not constant-fold the body,
  ;; possibly because the body could contain side effects.
  ;; However, this macro will normally be used from within
  ;; DEFINE-FUNCTION-AND-COMPILER-MACRO, which does constant-fold.
  (let ((element-type (vector-element-type point env)))
    (a:once-only (point)
      (a:with-gensyms (x y z)
        (let* ((vars (remove-duplicates vars))
               (want-x (loop for var in vars thereis (find #\x (string-downcase (string var)))))
               (want-y (loop for var in vars thereis (find #\y (string-downcase (string var)))))
               (want-z (loop for var in vars thereis (find #\z (string-downcase (string var)))))
               (var-exprs (loop for var in vars collect (trig-var-to-expr var x y z)))
               ;; Prevent +TAU+ from converting everything to DOUBLE-FLOAT.
               (tau (and element-type (not (eq element-type t))
                         (coerce +tau+ (irrationalize-number-type element-type))))
               (tau-x (or tau `(coerce +tau+ (irrationalize-number-type (type-of (aref ,point 0))))))
               (tau-y (or tau `(coerce +tau+ (irrationalize-number-type (type-of (aref ,point 1))))))
               (tau-z (or tau `(coerce +tau+ (irrationalize-number-type (type-of (aref ,point 2)))))))
          `(let* (,@(if want-x `((,x (* ,tau-x (aref ,point 0)))) '())
                  ,@(if want-y `((,y (* ,tau-y (aref ,point 1)))) '())
                  ,@(if want-z `((,z (* ,tau-z (aref ,point 2)))) '())
                  ;; Another possible optimization is to bind (* 2 X),
                  ;; (* 2 Y), etc., if they are repeated.
                  ;; But that may not be worth it, if it even actually
                  ;; improves performance.
                  ,@(loop for var in vars for expr in var-exprs
                          collect `(,var ,expr)))
             ,@body))))))

;;; HERE

;;;** Helpers

;;; The name HYPOT is less applicable to the n-ary Euclidean norm, but it
;;; suggests that it is computed carefully, so it is probably fine to
;;; keep it as is rather than renaming it to NORM.
;;;
;;; For a description of the algorithm, see
;;; <https://www.johndcook.com/blog/2010/06/02/whats-so-hard-about-finding-a-hypotenuse/>.
(defun hypot (&rest xs)
  "Return the norm of the vector of coordinates XS, computed carefully."
  (declare (dynamic-extent xs))
  (assert (not (null xs)))
  (let ((x1 (abs (pop xs))))
    (if (null xs) x1
        (let ((x2 (abs (pop xs))))
          (when (< x1 x2)
            (rotatef x1 x2))
          (let ((result
                  (if (or (zerop x1) (zerop x2))
                      (+ x1 (* 0 x2))   ; Contagion
                      (let ((r (/ x2 x1)))
                        (* x1 (sqrt (1+ (* r r))))))))
            (if (null xs) result
                (apply #'hypot result xs)))))))

(define-compiler-macro hypot (&rest xs &environment env)
  (assert (not (null xs)))
  (let* ((x1 (gensym (string 'x1-)))
         (x1-type (and (symbolp (first xs))
                       (concrete-float-type-p
                        (introspect-environment:variable-type (first xs) env))))
         (x2-type (and (second xs)
                       (symbolp (second xs))
                       (concrete-float-type-p
                        (introspect-environment:variable-type (second xs) env))))
         (same-types-p (and x1-type (or (null (second xs))
                                        (eq x1-type x2-type)))))
    `(let ((,x1 (abs ,(pop xs))))
       ,@(when same-types-p
           `((declare (,x1-type ,x1))))
       ,(if (null xs) x1
            (let ((x2 (gensym (string 'x2-))))
              `(let ((,x2 (abs ,(pop xs))))
                 ,@(when same-types-p
                     `((declare (,x2-type ,x2))))
                 (when (< ,x1 ,x2)
                   (rotatef ,x1 ,x2))
                 ,(let ((result (gensym (string 'result)))
                        (r (gensym (string 'r))))
                    `(let ((,result
                             (if (or (zerop ,x1) (zerop ,x2))
                                 ,(if same-types-p x1
                                      `(+ ,x1 (* 0 ,x2)))
                                 (let ((,r (/ ,x2 ,x1)))
                                   (* ,x1 (sqrt (1+ (* ,r ,r))))))))
                       ,(if (null xs) result
                            `(hypot ,result ,@xs))))))))))

(declaim (inline cross))
(defun cross (x1 y1 z1 x2 y2 z2)
  "Return (X1, Y1, Z1) cross (X2, Y2, Z2) as multiple values."
  (values (- (* y1 z2) (* z1 y2))
          (- (* z1 x2) (* x1 z2))
          (- (* x1 y2) (* y1 x2))))

(declaim (inline cross/pz))
(defun cross/pz (x y z)
  "Return (X, Y, Z) cross (0, 0, 1) as multiple values."
  (declare (ignore z))
  (values y (- x) 0))

(declaim (inline cross/zp))
(defun cross/zp (x y z)
  "Return (0, 0, 1) cross (X, Y, Z) as multiple values."
  (declare (ignore z))
  (values (- y) x 0))

;;; TODO Should probably use HYPOT here too.
(declaim (inline cross-norm-squared))
(defun cross-norm-squared (x1 y1 z1 x2 y2 z2)
  "Return the squared norm of (X1, Y1, Z1) cross (X2, Y2, Z2)."
  (multiple-value-bind (u v w) (cross x1 y1 z1 x2 y2 z2)
    (+ (* u u) (* v v) (* w w))))

(declaim (inline angle-between))
(defun angle-between (x1 y1 z1 x2 y2 z2)
  "Return the angle between (X1, Y1, Z1) and (X2, Y2, Z2)."
  (acos (the (float -1 1) (/ (+ (* x1 x2) (* y1 y2) (* z1 z2))
                             (sqrt (* (+ (* x1 x1) (* y1 y1) (* z1 z1))
                                      (+ (* x2 x2) (* y2 y2) (* z2 z2))))))))

(declaim (inline angle-between/z))
(defun angle-between/z (x y z)
  "Return the angle between (X, Y, Z) and (0, 0, 1)."
  (acos (the (float -1 1) (/ z (sqrt (+ (* x x) (* y y) (* z z)))))))

(declaim (inline pmove))
(defun pmove (x y z dx dy dz)
  "Translate (X, Y, Z) by (DX, DY, DZ)."
  (values (+ x dx) (+ y dy) (+ z dz)))

;;; Still useful for the version with vector d.
(declaim (inline pinvmove))
(defun pinvmove (x y z dx dy dz)
  "Translate (X, Y, Z) by (-DX, -DY, -DZ)."
  (values (- x dx) (- y dy) (- z dz)))

(declaim (inline pscale1))
(defun pscale1 (x y z k)
  "Scale (X, Y, Z) by K."
  (values (* x k) (* y k) (* z k)))

;;; (PSCALE1 X Y Z (/ K)) is not the same.
(declaim (inline pinvscale1))
(defun pinvscale1 (x y z k)
  "Scale (X, Y, Z) by 1/K."
  (values (/ x k) (/ y k) (/ z k)))

(declaim (inline pscale3))
(defun pscale3 (x y z kx ky kz)
  "Scale (X, Y, Z) by (KX, KY, KZ)."
  (values (* x kx) (* y ky) (* z kz)))

(declaim (inline pinvscale3))
(defun pinvscale3 (x y z kx ky kz)
  "Scale (X, Y, Z) by (1/KX, 1/KY, 1/KZ)."
  (values (/ x kx) (/ y ky) (/ z kz)))

;;; Zero angles are checked before calling the PROTATE functions.

;;; See section 3 of <http://scipp.ucsc.edu/~haber/ph216/rotation_12.pdf>
;;; or section 9.2 of <https://hdl.handle.net/2134/18050> for the
;;; derivation of the rotation matrix.
(declaim (inline protate))
(defun protate (x y z u v w angle)
  "Rotate (X, Y, Z) about axis (U, V, W) by ANGLE."
  (let* ((axis-norm (hypot u v w))
         (u (/ u axis-norm))
         (v (/ v axis-norm))
         (w (/ w axis-norm))
         (c (cos angle))
         (s (sin angle))
         (1-c (- 1 c))
         (uv-uvc (* u v 1-c))
         (vw-vwc (* v w 1-c))
         (wu-wuc (* w u 1-c))
         (us (* u s))
         (vs (* v s))
         (ws (* w s)))
    (values (+ (* x (+ c (* u u 1-c))) (* y (- uv-uvc ws)) (* z (+ wu-wuc vs)))
            (+ (* y (+ c (* v v 1-c))) (* x (+ uv-uvc ws)) (* z (- vw-vwc us)))
            (+ (* z (+ c (* w w 1-c))) (* x (- wu-wuc vs)) (* y (+ vw-vwc us))))))

(declaim (inline protate/x))
(defun protate/x (x y z angle)
  (let ((c (cos angle))
        (s (sin angle)))
    (values x
            (+ (* y c) (* z (- s)))
            (+ (* z c) (* y (+ s))))))

(declaim (inline protate/y))
(defun protate/y (x y z angle)
  (let ((c (cos angle))
        (s (sin angle)))
    (values (+ (* x c) (* z (+ s)))
            y
            (+ (* z c) (* x (- s))))))

(declaim (inline protate/z))
(defun protate/z (x y z angle)
  (let ((c (cos angle))
        (s (sin angle)))
    (values (+ (* x c) (* y (- s)))
            (+ (* y c) (* x (+ s)))
            z)))

(declaim (inline porient))
(defun porient (x y z u v w)
  "Orient (X, Y, Z) along axis (U, V, W)."
  (let ((angle (angle-between/z u v w)))
    (multiple-value-bind (u v w) (cross/zp u v w)
      (protate x y z u v w angle))))

(declaim (inline porient/+x))
(defun porient/+x (x y z)
  "Orient (X, Y, Z) along axis (+1, 0, 0)."
  (values z y (- x)))

(declaim (inline porient/-x))
(defun porient/-x (x y z)
  "Orient (X, Y, Z) along axis (-1, 0, 0)."
  (values (- z) y x))

(declaim (inline porient/+y))
(defun porient/+y (x y z)
  "Orient (X, Y, Z) along axis (0, +1, 0)."
  (values x z (- y)))

(declaim (inline porient/-y))
(defun porient/-y (x y z)
  "Orient (X, Y, Z) along axis (0, -1, 0)."
  (values x (- z) y))

(declaim (inline porient/+z))
(defun porient/+z (x y z)
  "Orient (X, Y, Z) along axis (0, 0, +1)."
  (values x y z))

(declaim (inline porient/-z))
(defun porient/-z (x y z)
  "Orient (X, Y, Z) along axis (0, 0, -1)."
  (values x y (- z)))

(defmacro expand-poperation-into (operation p &rest args)
  (check-type operation symbol)
  (check-type p symbol)
  `(multiple-value-bind (x y z)
       (,operation (aref ,p 0) (aref ,p 1) (aref ,p 2)
                   ,@(loop for (kind arg) on args by #'cddr
                           do (check-type kind (member :scalar :vector))
                              (check-type arg symbol)
                           if (eq kind :scalar)
                             collect arg
                           else
                             nconc (list `(aref ,arg 0) `(aref ,arg 1) `(aref ,arg 2))))
     (setf (aref ,p 0) x (aref ,p 1) y (aref ,p 2) z)))

(defmacro define-poperation-into (name operation args)
  `(progn
     (declaim (inline ,name))
     (defun ,name ,(remove-if #'keywordp args)
       (expand-poperation-into ,operation ,@args))))

(define-poperation-into pmove-into pmove (p :vector d))
(define-poperation-into pinvmove-into pinvmove (p :vector d))
(define-poperation-into pscale1-into pscale1 (p :scalar k))
(define-poperation-into pinvscale1-into pinvscale1 (p :scalar k))
(define-poperation-into pscale3-into pscale3 (p :vector k))
(define-poperation-into pinvscale3-into pinvscale3 (p :vector k))
(define-poperation-into protate-into protate (p :vector v :scalar angle))
(define-poperation-into protate/x-into protate/x (p :scalar angle))
(define-poperation-into protate/y-into protate/y (p :scalar angle))
(define-poperation-into protate/z-into protate/z (p :scalar angle))
(define-poperation-into porient-into porient (p :vector v))
(define-poperation-into porient/+x-into porient/+x (p))
(define-poperation-into porient/+y-into porient/+y (p))
(define-poperation-into porient/+z-into porient/+z (p))
(define-poperation-into porient/-x-into porient/-x (p))
(define-poperation-into porient/-y-into porient/-y (p))
(define-poperation-into porient/-z-into porient/-z (p))

;;;** Primitive shapes

(defsection @primitive-shapes (:title "Primitive shapes")
  (sphere function)
  (cylinder function)
  (box function))

(define-function-and-compiler-macro sphere (point)
  "Return the signed distance to the unit sphere from POINT.
The unit sphere is centered at the origin and has radius 1."
  (a:once-only (point)
    `(- (hypot (aref ,point 0) (aref ,point 1) (aref ,point 2)) 1)))

(declaim (ftype (function (&key (:radius (real 0)) (:center vector) (:real-type t))
                          (values function &optional))
                sphere*))
(defun sphere* (&key (radius 1/10) (center #(0 0 0)) (real-type 'real))
  (assert (subtypep real-type 'real) () "~S is not a subtype of REAL." real-type)
  (let* ((irrationalized-real-type (irrationalize-number-type real-type))
         (radius (coerce radius irrationalized-real-type))
         ;; TODO Check length of center vector?
         (center-x (coerce (aref center 0) irrationalized-real-type))
         (center-y (coerce (aref center 1) irrationalized-real-type))
         (center-z (coerce (aref center 2) irrationalized-real-type)))
    (nth-value 0 (compile nil `(lambda (point)
                                 (declare #+sbcl (sb-ext:muffle-conditions sb-ext:compiler-note)
                                          (optimize speed)
                                          ((simple-array ,real-type (3)) point))
                                 (let ((x (- (aref point 0) ,center-x))
                                       (y (- (aref point 1) ,center-y))
                                       (z (- (aref point 2) ,center-z)))
                                   (- (sqrt (+ (* x x) (* y y) (* z z)))
                                      ,radius)))))))

(define-function-and-compiler-macro cylinder (point)
  "Return the signed distance to the unit cylinder from POINT.
The unit cylinder is centered at the origin, has radius 1 and its axis
is the $z$ axis."
  (a:once-only (point)
    `(- (sqrt (cross-norm-squared
               (aref ,point 0) (aref ,point 1) (aref ,point 2)
               0 0 1))
        1)))

(declaim (ftype (function (&key (:radius (real 0))
                                (:center vector)
                                (:axis vector)
                                (:real-type t))
                          (values function &optional))
                cylinder*))
(defun cylinder* (&key (radius 1/10)
                    (center #(0 0 0))
                    (axis #(0 0 1))
                    (real-type 'real))
  (assert (subtypep real-type 'real) () "~S is not a subtype of REAL." real-type)
  (let* ((irrationalized-real-type (irrationalize-number-type real-type))
         (radius (coerce radius irrationalized-real-type))
         ;; TODO Check length of center and axis vectors?
         (center-x (coerce (aref center 0) irrationalized-real-type))
         (center-y (coerce (aref center 1) irrationalized-real-type))
         (center-z (coerce (aref center 2) irrationalized-real-type))
         (axis-x (coerce (aref axis 0) irrationalized-real-type))
         (axis-y (coerce (aref axis 1) irrationalized-real-type))
         (axis-z (coerce (aref axis 2) irrationalized-real-type)))
    (nth-value 0 (compile nil `(lambda (point)
                                 (declare #+sbcl (sb-ext:muffle-conditions sb-ext:compiler-note)
                                          (optimize speed)
                                          ((simple-array ,real-type (3)) point))
                                 (- (sqrt (/ (cross-norm-squared
                                              (- (aref point 0) ,center-x)
                                              (- (aref point 1) ,center-y)
                                              (- (aref point 2) ,center-z)
                                              ,axis-x ,axis-y ,axis-z)
                                             ,(+ (* axis-x axis-x)
                                                 (* axis-y axis-y)
                                                 (* axis-z axis-z))))
                                    ,radius))))))

;;; Formula at <https://iquilezles.org/articles/distfunctions/>.
(define-function-and-compiler-macro box (point)
  "Return the signed distance to the unit box from POINT.
The unit box's corners are (-1,-1,-1) and (1,1,1)."
  (a:once-only (point)
    (a:with-gensyms (x y z)
      `(let ((,x (- (abs (aref ,point 0)) 1))
             (,y (- (abs (aref ,point 1)) 1))
             (,z (- (abs (aref ,point 2)) 1)))
         ;; TODO: Forbid integers?
         ;; Would make sense, since SQRT will return floats.
         (+ (sqrt (let ((,x (max ,x (float 0 ,x)))
                        (,y (max ,y (float 0 ,y)))
                        (,z (max ,z (float 0 ,z))))
                    (+ (* ,x ,x) (* ,y ,y) (* ,z ,z))))
            (min (max ,x ,y ,z) 0))))))

;;;** Strut-based cellular solids

(defmacro %x-strut (x y z)
  `(cross-norm-squared ,x ,y ,z 1 0 0))

(defmacro %y-strut (x y z)
  `(cross-norm-squared ,x ,y ,z 0 1 0))

(defmacro %z-strut (x y z)
  `(cross-norm-squared ,x ,y ,z 0 0 1))

(defmacro %xy-struts (x y z)
  `(min (%x-strut ,x ,y ,z) (%y-strut ,x ,y ,z)))

(defmacro %xyz-struts (x y z)
  `(min (%x-strut ,x ,y ,z) (%y-strut ,x ,y ,z) (%z-strut ,x ,y ,z)))

(define-function-and-compiler-macro so (x y z)
  `(sqrt (%xyz-struts ,x ,y ,z)))

(defmacro %bco (x y z)
  `(min (cross-norm-squared ,x ,y ,z 1 1 1)
        (cross-norm-squared ,x ,y ,z 1 1 -1)
        (cross-norm-squared ,x ,y ,z 1 -1 1)
        (cross-norm-squared ,x ,y ,z 1 -1 -1)))

(define-function-and-compiler-macro bco (x y z)
  `(sqrt (/ (%bco ,x ,y ,z) 3)))

(define-function-and-compiler-macro bco-z (x y z)
  `(sqrt (min (/ (%bco ,x ,y ,z) 3)
              (%z-strut ,x ,y ,z))))

(define-function-and-compiler-macro bco-xy (x y z)
  `(sqrt (min (/ (%bco ,x ,y ,z) 3)
              (%xy-struts ,x ,y ,z))))

(define-function-and-compiler-macro bco-xyz (x y z)
  `(sqrt (min (/ (%bco ,x ,y ,z) 3)
              (%xyz-struts ,x ,y ,z))))

(defmacro %s-fco (x y z)
  `(min (cross-norm-squared ,x ,y ,z 0 1 1)
        (cross-norm-squared ,x ,y ,z 0 1 -1)
        (cross-norm-squared ,x ,y ,z 1 0 1)
        (cross-norm-squared ,x ,y ,z 1 0 -1)))

(define-function-and-compiler-macro s-fco (x y z)
  `(sqrt (/ (%s-fco ,x ,y ,z) 2)))

(define-function-and-compiler-macro s-fco-z (x y z)
  `(sqrt (min (/ (%s-fco ,x ,y ,z) 2)
              (%z-strut ,x ,y ,z))))

(defmacro %fco (x y z)
  `(min (%s-fco ,x ,y ,z)
        (cross-norm-squared ,x ,y ,z 1 1 0)
        (cross-norm-squared ,x ,y ,z 1 -1 0)))

(define-function-and-compiler-macro fco (x y z)
  `(sqrt (/ (%fco ,x ,y ,z) 2)))

(define-function-and-compiler-macro fco-z (x y z)
  `(sqrt (min (/ (%fco ,x ,y ,z) 2)
              (%z-strut ,x ,y ,z))))

(define-function-and-compiler-macro fco-xy (x y z)
  `(sqrt (min (/ (%fco ,x ,y ,z) 2)
              (%xy-struts ,x ,y ,z))))

(define-function-and-compiler-macro fco-xyz (x y z)
  `(sqrt (min (/ (%fco ,x ,y ,z) 2)
              (%xyz-struts ,x ,y ,z))))

(defmacro %s-fbco (x y z)
  `(min (/ (%s-fco ,x ,y ,z) 2)
        (/ (%bco ,x ,y ,z) 3)))

(define-function-and-compiler-macro s-fbco (x y z)
  `(sqrt (%s-fbco ,x ,y ,z)))

(define-function-and-compiler-macro s-fbco-z (x y z)
  `(sqrt (min (%s-fbco ,x ,y ,z)
              (%z-strut ,x ,y ,z))))

(defmacro %fbco (x y z)
  `(min (/ (%fco ,x ,y ,z) 2)
        (/ (%bco ,x ,y ,z) 3)))

(define-function-and-compiler-macro fbco (x y z)
  `(sqrt (%fbco ,x ,y ,z)))

(define-function-and-compiler-macro fbco-z (x y z)
  `(sqrt (min (%fbco ,x ,y ,z)
              (%z-strut ,x ,y ,z))))

(define-function-and-compiler-macro fbco-xy (x y z)
  `(sqrt (min (%fbco ,x ,y ,z)
              (%xy-struts ,x ,y ,z))))

(define-function-and-compiler-macro fbco-xyz (x y z)
  `(sqrt (min (%fbco ,x ,y ,z)
              (%xyz-struts ,x ,y ,z))))

;;;** TPMS-like lattices
;;;
;;; The equations for the lattices are from
;;; <https://github.com/jwf23/Equation-Based-Lattice-Structure-Dataset>.
;;; See also
;;; <https://kenbrakke.com/evolver/examples/periodic/periodic.html>.

(defsection @tpms-lattices (:title "TPMS-like lattices")
  (gyroid function)
  (d-surface function)
  (p-surface function)
  (iwp-surface function)
  (neovius function)
  (cy-surface function)
  (lidinoid function)
  (octo-surface function)
  (frd-surface function)
  (s-surface function)
  (p+cp-surface function)
  (split-p function)
  (f-surface function)
  (cd-surface function)
  (gp-surface function)
  (gp2-surface function)
  (dp-surface function)
  (k-surface function)
  (cs-surface function)
  (y-surface function)
  (pmy-surface function)
  (cpmy-surface function)
  (c-i2-y**-surface function)
  (w-surface function)
  (q*-surface function)
  (cg-surface function)
  (slotted-p function))

;;; cg-surface
;;; sp-spp-surface
;;; hpp-r-tp-rp
;;; c-i2-y**
;;; p+cp
;;; cpmy-surface
;;; cs-surface
;;; c-clp
;;; cs
;;; cclp-surface
;;;
;;; FIXME
;;; hmm there is a kp surface, so using p for prime is not a great idea.
;;; also, what about clp being like c(lp)?
;;; make it convenient for cli access, e.g., cesogen gyroid c-g c-s c-pmy
;;; complementary-g
;;; complementary-s
;;; complementary-pmy
;;;
;;; maybe gprime2
;;; gprime-surface
;;; gprimeprime

(define-function-and-compiler-macro gyroid (point)
  "Evaluate Schoen's G (gyroid) surface at POINT.
The unit cell is of size 1×1×1."
  `(with-trig (,point sx sy sz
                      cx cy cz)
     (+ (* cx sy) (* cy sz) (* cz sx))))

(define-function-and-compiler-macro d-surface (point)
  "Evaluate Schwarz's D (diamond) surface at POINT.
The unit cell is of size 1×1×1."
  `(with-trig (,point sx sy sz
                      cx cy cz)
     (+ (* sx sy sz) (* cx sy cz) (* cy sz cx) (* cz sx cy))))

(define-function-and-compiler-macro p-surface (point)
  "Evaluate Schwarz's P (primitive) surface at POINT.
The unit cell is of size 1×1×1."
  `(with-trig (,point cx cy cz)
     (+ cx cy cz)))

(define-function-and-compiler-macro iwp-surface (point)
  "Evaluate Schoen's I-WP surface at POINT.
The unit cell is of size 1×1×1."
  `(with-trig (,point cx cy cz c2x c2y c2z)
     (- (* 2 (+ (* cx cy) (* cy cz) (* cz cx)))
        (+ c2x c2y c2z))))

(define-function-and-compiler-macro neovius (point)
  "Evaluate Neovius's surface at POINT.
The unit cell is of size 1×1×1."
  `(with-trig (,point cx cy cz)
     (+ (* 4 cx cy cz) (* 3 (+ cx cy cz)))))

(define-function-and-compiler-macro cy-surface (point)
  "Evaluate the Fischer-Koch C(Y) surface at POINT.
The unit cell is of size 1×1×1."
  `(with-trig (,point sx sy sz s2x s2y s2z
                      cx cy cz)
     (+ (- (* sx sy sz)) (* s2x sy) (* s2y sz) (* s2z sx)
        (- (* cx cy cz)) (* cx s2y) (* cy s2z) (* cz s2x))))

(define-function-and-compiler-macro lidinoid (point)
  "Evaluate the lidinoid surface at POINT.
The unit cell is of size 1×1×1."
  `(with-trig (,point sx sy sz s2x s2y s2z
                      cx cy cz c2x c2y c2z)
     (+ (* s2x cy sz) (* s2y cz sx) (* s2z cx sy)
        (- (+ (* c2x c2y) (* c2y c2z) (* c2z c2x)))
        3/10)))

(define-function-and-compiler-macro octo-surface (point)
  "Evaluate Schoen's O,C-TO surface at POINT.
The unit cell is of size 1×1×1."
  `(with-trig (,point cx cy cz)
     (+ (* 3/5 (+ (* cx cy) (* cy cz) (* cz cx)))
        (* -2/5 (+ cx cy cz))
        1/4)))

(define-function-and-compiler-macro frd-surface (point)
  "Evaluate Schoen's F-RD surface at POINT.
The unit cell is of size 1×1×1."
  `(with-trig (,point cx cy cz c2x c2y c2z)
     (+ (* 8 cx cy cz) (* c2x c2y c2z)
        (- (+ (* c2x c2y) (* c2y c2z) (* c2z c2x))))))

(define-function-and-compiler-macro s-surface (point)
  "Evaluate the Fischer-Koch S surface at POINT.
The unit cell is of size 1×1×1."
  `(with-trig (,point sx sy sz
                      cx cy cz c2x c2y c2z)
     (+ (* c2x sy cz) (* c2y sz cx) (* c2z sx cy))))

(define-function-and-compiler-macro p+cp-surface (point)
  "Evaluate the P+C(P) surface at POINT.
The unit cell is of size 1×1×1."
  `(with-trig (,point cx cy cz c2x c2y c2z c3x c3y c3z)
     (+ (* 3/10 cx cy cz)
        (* 1/10 c2x c2y c2z)
        (* 2/10 (+ cx cy cz))
        (* 1/10 (+ c2x c2y c2z))
        (* 5/100 (+ c3x c3y c3z))
        (* 1/10 (+ (* cx cy) (* cy cz) (* cz cx))))))

(define-function-and-compiler-macro split-p (point)
  "Evaluate the split P surface at POINT.
The unit cell is of size 1×1×1."
  `(with-trig (,point sx sy sz s2x s2y s2z
                      cx cy cz c2x c2y c2z)
     (+ (* 11/10 (+ (* s2x cy sz) (* s2y cz sx) (* s2z cx sy)))
        (* -1/5 (+ (* c2x c2y) (* c2y c2z) (* c2z c2x)))
        (* -2/5 (+ c2x c2y c2z)))))

(define-function-and-compiler-macro f-surface (point)
  "Evaluate the F surface at POINT.
The unit cell is of size 1×1×1."
  `(with-trig (,point cx cy cz)
     (* cx cy cz)))

(define-function-and-compiler-macro cd-surface (point)
  "Evaluate Schoen's C(D) surface at POINT.
The unit cell is of size 1×1×1."
  `(with-trig (,point sz s3z sx+y s3x-y sx-3y
                      cz c3z cx-y c3x+y cx+3y)
     (+ (* c3x+y cz) (* s3x-y (- sz))
        (* cx+3y cz) (* sx-3y sz)
        (* cx-y c3z) (* sx+y (- s3z)))))

(define-function-and-compiler-macro gp-surface (point)
  "Evaluate the G′ surface at POINT.
The unit cell is of size 1×1×1."
  `(with-trig (,point sx sy sz s2x s2y s2z
                      cx cy cz)
     (+ (* s2x cy sz) (* s2y cz sx) (* s2z cx sy) 32/100)))

(define-function-and-compiler-macro gp2-surface (point)
  "Evaluate the G′₂ surface at POINT.
The unit cell is of size 1×1×1."
  `(with-trig (,point sx sy sz s2x s2y s2z
                      cx cy cz c2x c2y c2z)
     (+ (* 5 (+ (* s2x cy sz) (* s2y cz sx) (* s2z cx sy)))
        (* c2x c2y) (* c2y c2z) (* c2z c2x))))

(define-function-and-compiler-macro dp-surface (point)
  "Evaluate the D′ surface at POINT.
The unit cell is of size 1×1×1."
  `(with-trig (,point sx sy sz s2x s2y s2z
                      cx cy cz)
     (+ (* 1/2 (+ (* cx cy cz) (* sx cy sz) (* sy cz sx) (* sz cx sy)))
        (* -1/2 (+ (* s2x s2y) (* s2y s2z) (* s2z s2x)))
        -1/5)))

(define-function-and-compiler-macro k-surface (point)
  "Evaluate Karcher's K surface at POINT.
The unit cell is of size 1×1×1."
  `(with-trig (,point cx cy cz c2x c2y c2z)
     (+ (* 3/10 (+ cx cy cz (* cx cy) (* cy cz) (* cz cx)))
        (* -2/5 (+ c2x c2y c2z))
        1/5)))

(define-function-and-compiler-macro cs-surface (point)
  "Evaluate the C(S) surface at POINT.
The unit cell is of size 1×1×1.

Note that this is not the Fischer-Koch C(S) which was determined to be
the same as the P surface."
  `(with-trig (,point sx sy sz s2x s2y s2z s3x s3y s3z
                      cx cy cz c2x c2y c2z c3x c3y c3z)
     (+ c2x c2y c2z
        (* 2 (+ (* s2x cy s3z) (* s2y cz s3x) (* s2z cx s3y)
                (* s2x c3y sz) (* s2y c3z sx) (* s2z c3x sy))))))

(define-function-and-compiler-macro y-surface (point)
  "Evaluate the Fischer-Koch Y surface at POINT.
The unit cell is of size 1×1×1."
  `(with-trig (,point sx sy sz s2x s2y s2z
                      cx cy cz)
     (+ (* sx sy sz) (* cx s2y) (* cy s2z) (* cz s2x)
        (* cx cy cz) (* s2x sy) (* s2y sz) (* s2z sx))))

(define-function-and-compiler-macro pmy-surface (point)
  "Evaluate the ±Y surface at POINT.
The unit cell is of size 1×1×1."
  `(with-trig (,point sx sy sz s2x s2y s2z
                      cx cy cz)
     (+ (* 2 cx cy cz) (* s2x sy) (* s2y sz) (* s2z sx))))

(define-function-and-compiler-macro cpmy-surface (point)
  "Evaluate the C(±Y) surface at POINT.
The unit cell is of size 1×1×1."
  `(with-trig (,point sx sy sz s2x s2y s2z
                      cx cy cz)
     (+ (* -2 cx cy cz) (* s2x sy) (* s2y sz) (* s2z sx))))

(define-function-and-compiler-macro c-i2-y**-surface (point)
  "Evaluate the C(I₂-Y**) surface at POINT.
The unit cell is of size 1×1×1."
  `(with-trig (,point sx sy sz s2x s2y s2z
                      cx cy cz c2x c2y c2z)
     (+ (* 2 (* s2x cy sz) (* s2y cz sx) (* s2z cx sy))
        (* c2x c2y) (* c2y c2z) (* c2z c2x))))

(define-function-and-compiler-macro w-surface (point)
  "Evaluate the W surface at POINT.
The unit cell is of size 1×1×1."
  `(with-trig (,point cx cy cz c2x c2y c2z)
     (- (+ (* c2x cy) (* c2y cz) (* c2z cx))
        (+ (* cx c2y) (* cy c2z) (* cz c2x)))))

(define-function-and-compiler-macro q*-surface (point)
  "Evaluate the Q* surface at POINT.
The unit cell is of size 1×1×1."
  `(with-trig (,point sz cx cy cz cx-y)
     (+ (* (- cx (* 2 cy)) cz)
        ;; TODO Merge the sign in?
        (- (* (sqrt 3) sz (- cx-y cx)))
        (* cx-y cz))))

(define-function-and-compiler-macro cg-surface (point)
  "Evaluate the C(G) surface at POINT.
The unit cell is of size 1×1×1."
  `(with-trig (,point sx sy sz s3x s3y s3z
                      cx cy cz c3x c3y c3z)
     (+ (* 3 (+ (* sx cy) (* sy cz) (* sz cx)))
        (* 2 (+ (* s3x cy) (* s3y cz) (* s3z cx)))
        (* -2 (+ (* sx c3y) (* sy c3z) (* sz c3x))))))

(define-function-and-compiler-macro slotted-p (point)
  "Evaluate the slotted P surface at POINT.
The unit cell is of size 1×1×1."
  `(with-trig (,point cx cy cz c2x c2y c2z)
     (- (+ (* -2 (+ (* cx cy) (* cy cz) (* cz cx)))
           (* -2 (+ c2x c2y c2z))
           (* c2x cy) (* c2y cz) (* c2z cx))
        (+ (* cx c2y) (* cy c2z) (* cz c2x)))))

;;;** Operations

;;; TODO Define some kind of DEFINE-OPERATION which stores metadata
;;; about which arguments need to be recurred over so that the
;;; operations can be defined outside of MAKE-SDF and so that they can
;;; be reused in SIDIFUN/2D.
;;; It might fill a hash table with the argument information, including
;;; a mapping of the operation names and the uninterned corresponding
;;; macro name.
;;; It would also automatically generate the individual functions, e.g.,
;;; MOVE, by invoking them with MAKE-SDF.
;;;
;;; For now, users can define their own functions and use them with
;;; IDENTITY.

;;; TODO Maybe add add WITH-SDF which defines the dynamic-extent SDF via
;;; FLET, which would allow inlining it.

(defsection @operations (:title "Operations")
  (make-sdf macro)
  (identity function)
  (complement function)
  (union function)
  (intersection function)
  (difference function)
  (offset function)
  (shell function)
  (move function)
  (scale function)
  (rotate function)
  (orient function)
  (equation function)
  (generate-sdf function))

;;; TODO Describe the grammar of OPERATION.
;;; Use the IDENTITY operation to escape function calls from the DSL.
;;; Hmm, there might not be any grammar to describe anymore, except for
;;; the IDENTITY thing.
;;;
;;; Orientations of specific SDFs could be detected, like for cylinders,
;;; to make a more optimized SDF.
;;; Could also optimize chained rotations, etc.
;;;
;;; In order to add the (SAFETY 0) declaration to the SDF, we would need
;;; to explicitly CHECK-TYPE the input point rather than relying on the
;;; declaration to signal an error.
;;; The other arguments are checked, so it might be feasible.
;;; Or, add the :OPTIMIZE keyword parameter.
(defmacro expanding (options aliases &body body)
  "Return the SDF corresponding to OPERATION.

```cl-transcript
(flet ((sphere1 (x)
         (- (sqrt (+ (expt (- (aref x 0) -0.5d0) 2)
                     (expt (- (aref x 1) 0d0) 2)
                     (expt (- (aref x 2) 0d0) 2)))
            1d0))
       (sphere2 (x)
         (- (sqrt (+ (expt (- (aref x 0) 0.5d0) 2)
                     (expt (- (aref x 1) 0d0) 2)
                     (expt (- (aref x 2) 0d0) 2)))
            1d0)))
  (let ((f (make-sdf (union #'sphere1 #'sphere2))))
    (list (funcall f #(0d0 0d0 0d0))
          (funcall f #(-0.5d0 0d0 0d0))
          (funcall f #(0.5d0 0d0 0d0))
          (funcall f #(-1.5d0 0d0 0d0))
          (funcall f #(1.5d0 0d0 0d0)))))
;;; => (-0.5d0 -1.0d0 -1.0d0 0.0d0 0.0d0)
```"
  (flet ((parse-args (operation required-args actual-args)
           (loop with var = nil
                 with actual-arg = nil
                 for (kind required-arg) on required-args by #'cddr
                 do (check-type kind (member :scalar :vector :scalar-or-vector))
                    (check-type required-arg (and symbol (not null)))
                 when (endp actual-args)
                   do (error "~A operation requires ~A arguments." operation required-args)
                 do (setf var (gensym (string required-arg))
                          actual-arg (pop actual-args))
                 collect var into vars
                 collect `(,var ,actual-arg) into bindings
                 collect `(check-type ,var ,(ecase kind
                                              (:scalar 'real)
                                              (:vector '(vector * 3))
                                              (:scalar-or-vector '(or real (vector * 3)))))
                   into type-checks
                 finally (unless (endp actual-args)
                           (error "~A operation contains trailing arguments ~S." operation actual-args))
                         (return (values vars bindings type-checks)))))
    ;; Explicit DESTRUCTURING-BIND to fix indentation.
    (destructuring-bind (&key (scalar-type ''real)) options
      (let ((aliases (reverse aliases)) ; so that later take precedence
            (bindings nil)
            (type-checks nil)
            (counter 0)
            (point (gensym (string 'point))))
        (macrolet ((with-args (operation vars args &body body)
                     (let ((var-names (gensym (string 'var-names)))
                           (local-bindings (gensym (string 'local-bindings)))
                           (local-type-checks (gensym (string 'local-type-checks))))
                       `(multiple-value-bind (,var-names ,local-bindings ,local-type-checks)
                            (parse-args ,operation ',vars ,args)
                          (destructuring-bind (,@(remove-if #'keywordp vars)) ,var-names
                            (prog1 ,@body
                              ;; Evaluate arguments following the SDF
                              ;; after any arguments following inner SDFs.
                              (loop for binding in ,local-bindings
                                    do (push binding bindings))
                              (loop for type-check in ,local-type-checks
                                    do (push type-check type-checks))))))))
          (labels ((mutating-p (operation)
                     (destructuring-bind (operation function . args)
                         (if (consp operation) operation `(identity ,operation))
                       (declare (ignore args))
                       (let ((cell (assoc operation aliases)))
                         (unless (null cell)
                           (destructuring-bind (alias* operation*) cell
                             (declare (ignore alias*))
                             (setf operation operation*))))
                       (case operation
                         ((identity function complement offset shell)
                          (and (listp function) (mutating-p function)))
                         ((union intersection difference) nil)
                         ((move scale rotate orient) t)
                         (t (error "SDF operation ~S is unknown." operation)))))
                   (recur (operation) ; has side effects from WITH-ARGS, so call only once per form
                     (destructuring-bind (operation function . args)
                         (if (consp operation) operation `(identity ,operation))
                       (let ((cell (assoc operation aliases)))
                         (unless (null cell)
                           (destructuring-bind (alias* operation*) cell
                             (declare (ignore alias*))
                             (setf operation operation*))))
                       (case operation
                         (identity
                          (when (null function)
                            (error "NIL is not a function."))
                          (with-args 'identity () args
                            (cond
                              ((and (consp function) (eq 'function (first function)))
                               (destructuring-bind (function . args) (rest function)
                                 (unless (endp args)
                                   (error "FUNCTION operator contains trailing arguments ~S." args))
                                 ``(,',function ,',point)))
                              (t
                               (let ((var (gensym (if (symbolp function)
                                                      (string function)
                                                      (format nil "~A~A-" 'fn
                                                              (prog1 counter
                                                                (incf counter)))))))
                                 (push `(,var ,function) bindings)
                                 ``(funcall ,,var ,',point))))))
                         (function
                          (when (null function)
                            (error "NIL is not a function."))
                          (with-args 'function () args
                            ``(,',function ,',point)))
                         (complement
                          (with-args 'complement () args
                            ``(- ,,(recur function))))
                         (union
                          ``(min (with-point (,',point ,,(mutating-p function))
                                   ,,(recur function))
                             ,,@(mapcar (lambda (operation)
                                          ``(with-point (,',point ,,(mutating-p operation))
                                              ,,(recur operation)))
                                        args)))
                         (intersection
                          ``(max (with-point (,',point ,,(mutating-p function))
                                   ,,(recur function))
                             ,,@(mapcar (lambda (operation)
                                          ``(with-point (,',point ,,(mutating-p operation))
                                              ,,(recur operation)))
                                        args)))
                         (difference
                          ``(max (with-point (,',point ,,(mutating-p function))
                                   ,,(recur function))
                             ,,@(mapcar (lambda (operation)
                                          ``(with-point (,',point ,,(mutating-p operation))
                                              (- ,,(recur operation))))
                                        args)))
                         (offset        ; morphological dilation
                          (with-args 'offset (:scalar d) args
                            ``(- ,,(recur function) ,,d)))
                         (shell
                          (with-args 'shell (:scalar d) args
                            ``(- (abs ,,(recur function)) ,(/ ,d 2))))
                         (move
                          ;; Could constant-fold moving by 0, but it does not seem worth it.
                          (with-args 'move (:vector d) args
                            ``(progn
                                (pinvmove-into ,',point ,,d)
                                ,,(recur function))))
                         (scale
                          ;; Could constant-fold scaling by 1, but it does not seem worth it.
                          (with-args 'scale (:scalar-or-vector k) args
                            (let ((form (recur function)))
                              `(if (vectorp ,k)
                                   (cond ((every #'zerop ,k) (error "Cannot scale by 0."))
                                         (t `(progn
                                               (pinvscale3-into ,',point ,,k)
                                               (* ,,form ,(min (aref ,k 0) (aref ,k 1) (aref ,k 2))))))
                                   (cond ((zerop ,k) (error "Cannot scale by 0."))
                                         (t `(progn
                                               (pinvscale1-into ,',point ,,k)
                                               (* ,,form ,,k))))))))
                         (rotate
                          (with-args 'rotate (:vector v :scalar angle) args ; angle in radians
                            (let ((form (recur function))
                                  (vx `(aref ,v 0))
                                  (vy `(aref ,v 1))
                                  (vz `(aref ,v 2)))
                              `(cond
                                 ((every #'zerop ,v) (error "Cannot rotate about the zero vector."))
                                 ((zerop ,angle) ,form)
                                 (t
                                  ;; The angle needs to be negated for the inverse rotation.
                                  ;; Also, coerce it to ensure the transcendental functions return
                                  ;; the proper types.
                                  ;; Though SBCL seems to detect the proper types even without the coercion.
                                  ;; In the other operations, the arguments clearly undergo contagion.
                                  ,(let ((angle `(coerce (- ,angle) ,scalar-type)))
                                     ``(progn
                                         ,(cond
                                            ((and (zerop ,vy) (zerop ,vz)) `(protate/x-into ,',point ,(* ,angle (signum ,vx))))
                                            ((and (zerop ,vx) (zerop ,vz)) `(protate/y-into ,',point ,(* ,angle (signum ,vy))))
                                            ((and (zerop ,vx) (zerop ,vy)) `(protate/z-into ,',point ,(* ,angle (signum ,vz))))
                                            (t `(protate-into ,',point ,,v ,,angle)))
                                         ,,form)))))))
                         (orient
                          (with-args 'rotate (:vector v) args
                            (let ((form (recur function))
                                  (vx `(aref ,v 0))
                                  (vy `(aref ,v 1))
                                  (vz `(aref ,v 2)))
                              `(cond
                                 ((every #'zerop ,v) (error "Cannot orient along the zero vector."))
                                 ((and (zerop ,vx) (zerop ,vy) (plusp ,vz)) ,form)
                                 (t
                                  `(progn
                                     ,(cond
                                        ((and (plusp ,vx) (zerop ,vy) (zerop ,vz)) `(porient/-x-into ,',point))
                                        ((and (minusp ,vx) (zerop ,vy) (zerop ,vz)) `(porient/+x-into ,',point))
                                        ((and (zerop ,vx) (plusp ,vy) (zerop ,vz)) `(porient/-y-into ,',point))
                                        ((and (zerop ,vx) (minusp ,vy) (zerop ,vz)) `(porient/+y-into ,',point))
                                        ((and (zerop ,vx) (zerop ,vy) (plusp ,vz)) `(porient/-z-into ,',point))
                                        (t `(porient-into ,',point ,,v))) ; XXX negate?? pinvorient-into??
                                     ,,form))))))
                         (t
                          (error "SDF operation ~S is unknown." operation))))))
            (destructuring-bind (operation) body
              (let ((form (recur operation)))
                `(let (,@(reverse bindings))
                   ,@(reverse type-checks)
                   `(lambda (,',point)
                      (declare (optimize speed)
                               ((simple-array ,,scalar-type (3)) ,',point))
                      (macrolet ((with-point ((point copy-p) &body body)
                                   (if copy-p
                                       `(let ((,point (copy-seq ,point)))
                                          (declare (dynamic-extent ,point))
                                          ,@body)
                                       `(progn ,@body))))
                        (with-point (,',point ,,(mutating-p operation))
                          ,,form))))))))))))

;;; Rationale on the name: COMPILE takes a quoted form, but here it is
;;; called COMPILING, so it would suggest that the form is not quoted.
;;; It doesn't need to be quoted because we don't need to insert
;;; anything into it.
;;; Furthermore, it does compile the SDF.
;;;
;;; Note that if exporting from Cesogen, this should be COMPILING-SDF.
(defmacro compiling (options aliases &body body)
  `(values (compile nil (expanding ,options ,aliases ,@body))))


;;; Keep original name while I decide on COMPILE-SDF, COMPILE, or
;;; something else.
;;;
;;; To silence warnings via DECLARE, would need to put the DECLARE form
;;; into EXPAND-SDF's lambda.
(defmacro make-sdf (operation)
  `(let ((*error-output* (make-broadcast-stream)))
     (values (compile nil (expanding (:scalar-type 'double-float) ,operation)))))


;;; TODO Mention which operations are inexact.

(defmacro define-foperation (name args docstring)
  `(progn
     (defun ,name ,args
       ,@(if (null docstring) '() `(,docstring))
       (make-sdf (,name ,@args)))
     (define-compiler-macro ,name ,args
       `(make-sdf (,',name ,,@args)))))

(define-foperation identity (f) "Return F.")
(define-foperation complement (f) "Return the complement of F.")
(define-foperation offset (f d) "Return the morphological dilation of F by D.")
(define-foperation shell (f d) "Return the shell of F of thickness D.")
(define-foperation move (f d) "Return the translation of F by D.")
(define-foperation scale (f k) "Return the scaling of F by K.")
(define-foperation rotate (f v angle) "Return the rotation of F about axis V by ANGLE radians.")
(define-foperation orient (f v) "Return the orientation of F along axis V.")

(defun union (f1 &rest fs)
  "Return the approximate union of F1 and FS."
  (declare (dynamic-extent fs))
  (if (endp fs) f1
      (let ((f2 (pop fs)))
        (if (endp fs) (make-sdf (union f1 f2))
            (let ((f3 (pop fs)))
              (if (endp fs) (make-sdf (union f1 f2 f3))
                  (apply #'union (make-sdf (union f1 f2 f3)) fs)))))))

(define-compiler-macro union (f1 &rest fs)
  `(make-sdf (union ,f1 ,@fs)))

(defun intersection (f1 &rest fs)
  "Return the approximate intersection of F1 and FS."
  (declare (dynamic-extent fs))
  (if (endp fs) f1
      (let ((f2 (pop fs)))
        (if (endp fs) (make-sdf (intersection f1 f2))
            (let ((f3 (pop fs)))
              (if (endp fs) (make-sdf (intersection f1 f2 f3))
                  (apply #'intersection (make-sdf (intersection f1 f2 f3)) fs)))))))

(define-compiler-macro intersection (f1 &rest fs)
  `(make-sdf (intersection ,f1 ,@fs)))

(defun difference (f1 &rest fs)
  "Return the approximate difference of FS.
Any FS beyond the first are subtracted from the result of the first
difference."
  (declare (dynamic-extent fs))
  (if (endp fs) f1
      (let ((f2 (pop fs)))
        (if (endp fs) (make-sdf (difference f1 f2))
            (let ((f3 (pop fs)))
              (if (endp fs) (make-sdf (difference f1 f2 f3))
                  (apply #'difference (make-sdf (difference f1 f2 f3)) fs)))))))

(define-compiler-macro difference (f1 &rest fs)
  `(make-sdf (difference ,f1 ,@fs)))

;;; PARSE-NUMBER returns two values: the parsed number or NIL if the
;;; number is invalid, and the index in STRING that it stopped parsing
;;; at.
;;; The number representation accepted by PARSE-NUMBER is intentionally
;;; more constrained than that of either Lisp or ALGOL-likes.
;;; For this reason, SERAPEUM:PARSE-FLOAT, PARSE-NUMBER:PARSE-NUMBER and
;;; CL:READ-INPUT-FROM-STRING are unsuitable.
;;; See the test suite for examples of the syntax and a rationale for the
;;; unobvious design decisions.
;;;
;;; PARSE-NUMBER multiplies by 10 until the fractional part is 0 and then
;;; divides it appropriately, like SERAPEUM:PARSE-FLOAT, which does
;;; something similar to SBCL's reader.lisp.
;;; This is not always the best floating point approximation.
;;; See <https://dl.acm.org/doi/10.1145/93548.93557> (mentioned by
;;; <https://stackoverflow.com/a/150988>, which also offers information
;;; about going in the opposite direction).
(defun parse-number (string &key (start 0) end)
  (let ((index start)
        (end (or end (length string))))
    (labels ((peek () (if (< index end) (char string index) nil))
             (peek-n (n) (prog2 (incf index n) (peek) (decf index n)))
             (advance () (if (< index end) (incf index) nil))
             (digitp (&optional (char (peek)))
               (and (find char "0123456789") t))
             (exponentp ()
               (and (find (peek) "Ee") (find (peek-n 1) "0123456789+-") t)))
      ;; Caller must ensure the next character is a digit when calling
      ;; DO-DIGITS lest a leading underscore be ignored.
      (macrolet ((do-digits ((var) &body body)
                   (let ((char (gensym (string 'char))))
                     `(loop for ,char = (peek)
                            do (cond
                                 ((digitp ,char)
                                  (let ((,var (digit-char-p ,char)))
                                    ,@body)
                                  (advance))
                                 ((and (eql ,char #\_) (digitp (peek-n 1)))
                                  (advance))
                                 (t (loop-finish)))))))
        (unless (digitp)
          (return-from parse-number (values nil start)))
        (let ((number 0))
          (do-digits (digit)
            (setf number (+ (* number 10) digit)))
          (unless (eql (peek) #\.)
            (unless (exponentp)
              (return-from parse-number (values number index)))
            (return-from parse-number (values nil start)))
          (advance)
          (unless (digitp)
            (return-from parse-number (values nil start)))
          (let ((divisor 1))
            (do-digits (digit)
              (setf number (+ (* number 10) digit)
                    divisor (* divisor 10)))
            (unless (exponentp)
              (return-from parse-number
                (values (coerce (/ number divisor) *read-default-float-format*)
                        index)))
            (advance)
            (let ((exponent-sign 1))
              (when (case (peek)
                      (#\+ t)
                      (#\- (setf exponent-sign -1) t)
                      (t nil))
                (advance)
                (unless (digitp)
                  (return-from parse-number (values nil start))))
              (let ((exponent 0))
                (do-digits (digit)
                  (setf exponent (+ (* exponent 10) digit)))
                (values (coerce (/ (* number (expt 10 (* exponent-sign exponent)))
                                   divisor)
                                *read-default-float-format*)
                        index)))))))))

;;; Floats must have an integer part, like JSON, Ada, and ISO 6093:1985's
;;; recommendation for its NR2 representation.
;;; Floats must have a fractional part, like JSON, Ada and Zig.
;;; Numbers with exponents must have a decimal point, like
;;; ISO 6093:1985's NR3 representation, and thus they are unconditionally
;;; floats (unlike Ada); in other words, integers cannot take exponents.
;;; These constraints simplify the parsing considerably.
;;;
;;; Underscores are allowed to separate digits, like in Go, Julia, Rust
;;; and Zig.
;;; Leading zeros are allowed; also, they do not mean octal, like most
;;; new languages, and unlike Go.
;;; Only base 10 is supported; other bases are not as useful in
;;; equations.
;;;
;;; Like in Julia, the 'e' in '1e' does not look like an exponent, and
;;; 'e+' and 'e-' do, though they are incomplete.
;;; Although 1e1 could be interpreted as 1*e1 since integers cannot take
;;; exponents, the elsewhere quite common syntax is forbidden to avoid
;;; possible confusion.
;;;
;;; No exponent markers other than E and e because equations should
;;; contain only one kind of float.
;;; For this reason, suffixes like C's FfLlUu are unsupported.
;;;
;;; Digits are ASCII-only; other Unicode Nd characters are rejected.
;;; See <https://www.unicode.org/reports/tr44/#General_Category_Values> and
;;; <https://www.unicode.org/Public/15.1.0/ucd/extracted/DerivedNumericType.txt>.
#+(or)
(progn
  (macrolet ((match-values (form &body values)
               `(equal (multiple-value-list ,form) ',values)))
    (assert (match-values (parse-number "") nil 0))
    (assert (match-values (parse-number "_") nil 0))
    (assert (match-values (parse-number "_1") nil 0))
    (assert (match-values (parse-number ".") nil 0))
    (assert (match-values (parse-number ".1") nil 0)) ; integer digit required
    (assert (match-values (parse-number "+") nil 0))
    (assert (match-values (parse-number "+1") nil 0)) ; leading sign handled by operator
    (assert (match-values (parse-number "a") nil 0))
    (assert (match-values (parse-number "a1") nil 0))
    (assert (match-values (parse-number "123") 123 3))
    (assert (match-values (parse-number "1_2_3") 123 5)) ; underscores allowed
    (assert (match-values (parse-number "000") 0 3)) ; leading zeros allowed
    (assert (match-values (parse-number "08") 8 2)) ; they do not mean octal
    (assert (match-values (parse-number "0b") 0 1)) ; other bases unsupported
    (assert (match-values (parse-number "0o") 0 1))
    (assert (match-values (parse-number "0x") 0 1))
    (assert (match-values (parse-number "1_") 1 1))
    (assert (match-values (parse-number "1a") 1 1))
    (assert (match-values (parse-number "1e") 1 1)) ; does not look like exponent
    (assert (match-values (parse-number "1e1") nil 0)) ; integers cannot take exponents
    (assert (match-values (parse-number "1e+") nil 0))
    (assert (match-values (parse-number "1.") nil 0)) ; fractional digit required
    (assert (match-values (parse-number "1._") nil 0))
    (assert (match-values (parse-number "1.a") nil 0))
    (assert (match-values (parse-number "1.e") nil 0))
    (assert (match-values (parse-number "1.0123") 1.0123 6))
    (assert (match-values (parse-number "1.0_1_2_3") 1.0123 9))
    (assert (match-values (let ((*read-default-float-format* 'double-float))
                            (parse-number "1.0"))
                          1.0d0 3))
    (assert (match-values (parse-number "1.0_") 1.0 3))
    (assert (match-values (parse-number "1.0.") 1.0 3))
    (assert (match-values (parse-number "1.0a") 1.0 3))
    (assert (match-values (parse-number "1.0e") 1.0 3))
    (assert (match-values (parse-number "1.0e_") 1.0 3))
    (assert (match-values (parse-number "1.0e.") 1.0 3))
    (assert (match-values (parse-number "1.0e.1") 1.0 3))
    (assert (match-values (parse-number "1.0E1") 1.0e1 5))
    (assert (match-values (parse-number "1.0e1") 1.0e1 5))
    (assert (match-values (parse-number "1.0s1") 1.0 3)) ; only E and e markers allowed
    (assert (match-values (parse-number "1.0f1") 1.0 3))
    (assert (match-values (parse-number "1.0d1") 1.0 3))
    (assert (match-values (parse-number "1.0l1") 1.0 3))
    (assert (match-values (parse-number "1.0e+") nil 0)) ; incomplete exponent
    (assert (match-values (parse-number "1.0e-") nil 0))
    (assert (match-values (parse-number "1.0e+1") 1.0e+1 6))
    (assert (match-values (parse-number "1.0e-1") 1.0e-1 6))
    (assert (match-values (parse-number "1.0123e12") 1.0123e12 9))
    (assert (match-values (parse-number "1.0e1_2") 1.0e12 7))
    (assert (match-values (parse-number "1.0e00") 1.0e00 6)) ; leading zeros allowed
    (assert (match-values (let ((*read-default-float-format* 'double-float))
                            (parse-number "1.0e1"))
                          1.0d1 5))
    (assert (match-values (parse-number "1.0e1_") 1.0e1 5))
    (assert (match-values (parse-number "1.0e1.") 1.0e1 5))
    (assert (match-values (parse-number "1.0e1a") 1.0e1 5))))

;;; Julia has π and ℯ for the constants.
;;; They are treated as atoms.
;;; Could have τ.
;;; Treat them as global constants.
;;; Adding others of these would be backwards-compatibility
;;; breaking, though.
;;; Could maybe specifically add aliases for these in Cesogen,
;;; but not in Sidifun.
;;;
;;; Unicode letters are accepted, non-ASCII digits rejected.
;;;
;;; TODO Could maybe automatically convert underscores and
;;; camelcase to hyphens in the parser.
(defun tokenize-arithmetic (string)
  (let ((index 0)
        (length (length string)))
    (labels ((peek () (if (< index length) (char string index) nil))
             (advance () (if (< index length) (incf index) nil))
             (seek (pos) (setf index (min (max pos 0) length)))
             ;; TODO Add more whitespace? Page and Vt?
             ;; What does read-number-string do?
             (whitespacep (char)
               (and (find char '(#\Space #\Tab #\Return #\Linefeed #\Newline)) t))
             (operatorp (char) (and (find char "+-*/^()√∛") t))
             (digitp (char) (and (find char "0123456789") t))
             (wordp (char)
               (and char (or (alphanumericp char) (char= char #\_)))))
      (loop with tokens = '() for char = (peek) do
        (cond
          ((null char) (return (nreverse tokens)))
          ((whitespacep char)
           (loop do (advance) while (whitespacep (peek))))
          ((operatorp char)
           (push `(:operator ,char) tokens)
           (advance))
          ((digitp char)
           (multiple-value-bind (number end) (parse-number string :start index)
             (unless number
               (error "bad number in expression"))
             ;; FIXME If END is NIL, SEEK fails.
             (seek end)
             (let ((char (peek)))
               (if (or (wordp char) (eql char #\())
                   ;; Numeric literal coefficient, like Julia.
                   ;; See <https://docs.julialang.org/en/v1/manual/integers-and-floating-point-numbers/#man-numeric-literal-coefficients>.
                   ;; FIXME Cannot allow spaces after numeric literal coefficient.
                   ;; TODO Parens can also be coefficients.
                   ;; Let's see, only if next character is paren or var can this be a coefficient.
                   ;; Does this belong in the lexer?
                   (push `(:coefficient ,number) tokens)
                   (push `(:atom ,number) tokens)))))
          ((wordp char)                ; Digits will have matched before
           (let ((start index))
             (loop do (advance) while (wordp (peek)))
             (let ((name (subseq string start index)))
               ;; Julia forbids 'sin (x)'.
               ;; So if a name is immediately followed by a parenthesis,
               ;; it is a call.
               ;; Basically parens have to be right beside, or with
               ;; operators.
               (if (eql (peek) #\()
                   ;; NOTE: The *pi and *tau versions are not more
                   ;; precise than the regular versions, they are just
                   ;; provided for convenience.
                   (if (or (equal name "abs")
                           (equal name "exp")
                           (equal name "log")
                           (equal name "log2")
                           (equal name "log10")
                           (equal name "sqrt")
                           (equal name "cbrt")
                           (equal name "sin")
                           (equal name "sinh")
                           (equal name "asin")
                           (equal name "asinh")
                           (equal name "cos")
                           (equal name "cosh")
                           (equal name "acos")
                           (equal name "acosh")
                           (equal name "tan")
                           (equal name "tanh")
                           (equal name "atan")
                           (equal name "atanh"))
                       (push `(:call ,name) tokens)
                       (error "Function ~S is unknown." name))
                   (push `(:atom ,name) tokens)))))
          (t (error "bad expression")))))))

;;; FIXME Use https://www.johndcook.com/blog/2010/06/02/whats-so-hard-about-finding-a-hypotenuse/
;;; for hypotenuse for TPMS functions??
;;; hypot (hah hypot could act on args, I should implement that myself and use it everywhere)
;;;
;;; sinpi sintau
;;;
;;; https://docs.julialang.org/en/v1/manual/mathematical-operations/
;;; mentions https://github.com/JuliaMath/SpecialFunctions.jl for other
;;; special functions.
;;; For now I don't need them.
;;;
;;; TODO Make +,-,*,/ non associative like Julia?
;;; https://docs.julialang.org/en/v1/manual/mathematical-operations/#footnote-2
;;; Note sqrt operator is right-associative.

;;; For now, there is a static list of accepted variables and functions
;;; so their case in the input string is irrelevant.
;;; If more variables are accepted, then they should probably be
;;; case-sensitive, and so |x|, |y| and |z| would have to be used for the
;;; coordinates.
;;; Underscores and camelcase could maybe be translated to hyphens.
;;;
;;; TODO Make 'x y z' fail.
;;; TODO Make '(x-1)2' fail.
;;; TODO Convert implicit multiplication in the lexer. Oh, maybe make the atoms a coefficient. for implicit mult.
;;; TODO Multiple arguments and add atan2.
;;; TODO Forbid certain functions and variables.
;;; In fact, for now, could forbid everything but standard math functions and x,y,z as variables.
;;; Note that for now, multiple-argument functions are unsupported.
;;; FIXME Better way of dealing with type of pi?
(defun parse-arithmetic (string)
  (let ((tokens (tokenize-arithmetic string)))
    (symbol-macrolet ((sum-bp 1)
                      (product-bp 2)
                      (coefficient-bp 3)
                      (unary-bp 4)
                      (exponent-bp 5)
                      (call-bp 6))
      (labels ((prefix-bp (token)
                 (destructuring-bind (type value) token
                   (ecase type
                     (:atom 0)
                     (:coefficient coefficient-bp)
                     (:operator
                      (ecase value
                        ((#\+ #\- #\√ #\∛) unary-bp)))
                     (:call call-bp))))
               (infix-bp (token)
                 (if (null token) 0
                     (destructuring-bind (type value) token
                       (ecase type
                         (:atom product-bp)
                         (:operator
                          (ecase value
                            ((#\+ #\-) sum-bp)
                            ((#\* #\/) product-bp)
                            (#\^ exponent-bp)
                            (#\) 0)))))))
               (lispify (atom)
                 (etypecase atom
                   (number atom)
                   (character
                    (case atom
                      (#\ℯ `(exp (coerce 1 *read-default-float-format*)))
                      (#\π `(coerce pi *read-default-float-format*))
                      (t (intern (string-upcase atom)))))
                   (string
                    (cond ((equal atom "pi") `(coerce pi *read-default-float-format*))
                          (t (intern (string-upcase atom)))))))
               ;; TODO Hmm, munificent puts callparselet as infix and
               ;; groupparselet as prefix.
               ;; I guess if you find ( at the beginning of an
               ;; expression it's grouping, otherwise it's binary, sort
               ;; of.
               ;; TODO also munificent parses multiple arguments, I
               ;; should do that too.
               ;; But in my case I have call is checked in the lexer, so
               ;; I think it's prefix.
               ;; Because we are guaranteed that it is followed by
               ;; paren.
               ;; I think it needs to be in the lexer, so that 'sin (x)'
               ;; can be forbidden.
               ;; Why is mine different?
               ;; I cannot consume the paren, but I'm not at the paren
               ;; yet.
               (prefix (token)
                 (destructuring-bind (type value) token
                   (case type
                     (:atom (lispify value))
                     (:operator
                      (case value
                        (#\( (prog1 (expression 0)
                               (assert (equal (consume) '(:operator #\))))))
                        (#\√ `(sqrt ,(expression (prefix-bp token))))
                        (#\∛ `(expt ,(expression (prefix-bp token)) 1/3))
                        (t `(,(lispify value) ,(expression (prefix-bp token))))))
                     (:call
                      (assert (equal (peek) '(:operator #\()))
                      (cond ((equal value "cbrt") `(expt ,(expression (prefix-bp token)) 1/3))
                            ((equal value "log2") `(log ,(expression (prefix-bp token)) 2))
                            ((equal value "log10") `(log ,(expression (prefix-bp token)) 10))
                            (t `(,(lispify value) ,(expression (prefix-bp token))))))
                     (:coefficient `(* ,value ,(expression (prefix-bp token))))
                     (t (error "bad prefix token")))))
               (infix (token left)
                 (destructuring-bind (type value) token
                   (case type
                     (:atom `(* ,left ,(expression (infix-bp token))))
                     (:operator
                      (ecase value
                        ((#\+ #\- #\* #\/)
                         `(,(lispify value) ,left ,(expression (infix-bp token))))
                        ;; Right-associative
                        (#\^ `(expt ,left ,(expression (1- (infix-bp token)))))))
                     (t (error "bad infix token")))))
               (peek () (first tokens))
               (consume () (pop tokens))
               (expression (rbp)
                 (let ((token (consume)))
                   (unless token (error "empty"))
                   (let ((left (prefix token)))
                     (loop for token = (peek) while (< rbp (infix-bp token)) do
                       (unless (eql (first token) :atom) ; multiplication
                         (consume))
                       (setf left (infix token left)))
                     left))))
        (expression 0)))))

#+(or)
(progn
  (assert (equal (ignore-errors (parse-arithmetic "")) nil))
  (assert (equal (parse-arithmetic "x") 'x))
  (assert (equal (parse-arithmetic "+x") '(+ x)))
  (assert (equal (parse-arithmetic "-x") '(- x)))
  (assert (equal (parse-arithmetic "+--+x") '(+ (- (- (+ x))))))
  (assert (equal (parse-arithmetic "√√-x") '(sqrt (sqrt (- x))))) ; Example on Julia page
  (assert (equal (parse-arithmetic "-x*2") '(* (- x) 2)))
  (assert (equal (parse-arithmetic "+x+2") '(+ (+ x) 2)))
  (assert (equal (parse-arithmetic "-x^2") '(- (expt x 2))))
  (assert (equal (parse-arithmetic "x^-2") '(expt x (- 2))))
  (assert (equal (parse-arithmetic "2^-3^4") '(expt 2 (- (expt 3 4)))))
  (assert (equal (parse-arithmetic "x^2-1") '(- (expt x 2) 1)))
  (assert (equal (parse-arithmetic "sin(x)*2") '(* (sin x) 2)))
  (assert (equal (parse-arithmetic "sin(x)^2") '(expt (sin x) 2)))
  (assert (equal (parse-arithmetic "cbrt(x)") '(expt x 1/3)))
  (assert (equal (parse-arithmetic "log2(x)") '(log x 2)))
  (assert (equal (parse-arithmetic "log10(x)") '(log x 10)))
  (assert (equal (ignore-errors (parse-arithmetic "sin (x)")) nil))
  (assert (equal (ignore-errors (parse-arithmetic "notafunction(x)")) nil))
  (assert (equal (parse-arithmetic "2/x^1*u+3*sin(cos(y))/v-4/z/w")
                 '(- (+ (* (/ 2 (expt x 1)) u) (/ (* 3 (sin (cos y))) v)) (/ (/ 4 z) w))))
  (assert (equal (ignore-errors (parse-arithmetic "1.0e+x")) nil))
  (assert (equal (parse-arithmetic "1.0*e+x") '(+ (* 1.0 e) x)))
  ;; Examples on Julia page for implicit multiplication
  (assert (equal (parse-arithmetic "2x") '(* 2 x)))
  (assert (equal (parse-arithmetic "-2x") '(- (* 2 x))))
  (assert (equal (parse-arithmetic "2x^2") '(* 2 (expt x 2))))
  (assert (equal (parse-arithmetic "2^2x") '(expt 2 (* 2 x))))
  (assert (equal (parse-arithmetic "2(x-1)") '(* 2 (- x 1))))
  (assert (equal (parse-arithmetic "2(x-1)^2") '(* 2 (expt (- x 1) 2))))
  (assert (equal (parse-arithmetic "1/2im") '(/ 1 (* 2 im))))
  (assert (equal (parse-arithmetic "6/2(2+1)") '(/ 6 (* 2 (+ 2 1)))))
  (assert (equal (parse-arithmetic "(x-1)x") '(* (- x 1) x)))
  ;; Parenthesized expressions can only implicitly multiply variables. FIXME Passes.
  #+(or) (assert (equal (ignore-errors (parse-arithmetic "(x-1)2")) nil))
  ;; FIXME Fails. Should it give something?
  (assert (equal (ignore-errors (parse-arithmetic "(x-1)(x+1)")) nil))
  (assert (equal (ignore-errors (parse-arithmetic "x(x+1)")) nil)) ; function call
  ;; Additional implicit multiplication tests
  (assert (equal (parse-arithmetic "2sin(x)") '(* 2 (sin x))))
  #+(or) (assert (equal (ignore-errors (parse-arithmetic "2 x")) nil)) ; FIXME should fail
  #+(or) (assert (equal (ignore-errors (parse-arithmetic "x y")) nil)) ; FIXME should fail
  (assert (equal (ignore-errors (parse-arithmetic "2 (x-1)")) nil)))

;;; I think that if integer constants appear in the equation, the worst
;;; that can happen is reduced precision when computing an irrational or
;;; transcendental function.
;;; (The single float results from those functions when applied to
;;; integers would cast to a wider type only if short floats were
;;; different from single floats, which is uncommon in practice.)
;;; If the reduced precision happens, then the ideal thing would be to
;;; traverse the form and convert those integers to floats.
;;; However, when the types are declared, SBCL should be able to detect
;;; that the result of irrational and transcendental functions should be
;;; of those types, e.g., double float.
(declaim (ftype (function (string &key (:real-type t))
                          (values function &optional))
                equation))
(defun equation (string &key (real-type 'real))
  "Return the SDF corresponding to the equation in STRING."
  (assert (subtypep real-type 'real) ()
          "~S is not a subtype of REAL." real-type)
  (let ((optimizep (concrete-float-type-p real-type))
        (x (intern (string 'x)))
        (y (intern (string 'y)))
        (z (intern (string 'z))))
    (nth-value
     0 (compile
        nil `(lambda (point)
               ,@(when optimizep
                   `((declare #+sbcl (sb-ext:muffle-conditions sb-ext:compiler-note)
                              (optimize speed)
                              ((simple-array ,real-type (3)) point))))
               (let ((,x (aref point 0))
                     (,y (aref point 1))
                     (,z (aref point 2)))
                 (declare (ignorable ,x ,y ,z)
                          ,@(when optimizep
                              `((,real-type ,x ,y ,z))))
                 ,(parse-arithmetic string)))))))

(define-compiler-macro equation (&whole call string &key (real-type ''real) &environment env)
  (if (not (and (constantp string env)
                (constantp real-type env)))
      call
      (let ((string (eval string))
            (real-type (eval real-type)))
        (assert (subtypep real-type 'real) ()
                "~S is not a subtype of REAL." real-type)
        (let ((optimizep (concrete-float-type-p real-type))
              (x (intern (string 'x)))
              (y (intern (string 'y)))
              (z (intern (string 'z))))
          `(lambda (point)
             ,@(when optimizep
                 `((declare #+sbcl (sb-ext:muffle-conditions sb-ext:compiler-note)
                            (optimize speed)
                            ((simple-array ,real-type (3)) point))))
             (let ((,x (aref point 0))
                   (,y (aref point 1))
                   (,z (aref point 2)))
               (declare (ignorable ,x ,y ,z)
                        ,@(when optimizep
                            `((,real-type ,x ,y ,z))))
               ,(parse-arithmetic string)))))))

#+(or)
(-> strut-cellular-solid-sdf (#.(cons 'member all-strut-cellular-solids)
                              &key (:num-cells (real 0)) (:strut-radius (real 0)) (:real-type t))
    (values function &optional))
#+(or)
(defun strut-cellular-solid-sdf (kind &key (num-cells 1) (strut-radius 1/10) (real-type 'real))
  (assert (subtypep real-type 'real) () "~S is not a subtype of REAL." real-type)
  (let* ((num-cells (coerce num-cells real-type))
         (strut-radius (coerce strut-radius (irrationalize-number-type real-type)))
         (fun (find-symbol (symbol-name kind) '#:sidifun/3d)))
    (nth-value 0 (compile nil `(lambda (x y z)
                                 (declare #+sbcl (sb-ext:muffle-conditions sb-ext:compiler-note)
                                          (optimize speed)
                                          (,real-type x y z))
                                 ;; Need to bind these so that VARIABLE-TYPE is able
                                 ;; to query their types.
                                 (let ((x (- x (/ (fround (* x ,num-cells)) ,num-cells)))
                                       (y (- y (/ (fround (* y ,num-cells)) ,num-cells)))
                                       (z (- z (/ (fround (* z ,num-cells)) ,num-cells))))
                                   (declare (,real-type x y z))
                                   (- (,fun x y z) ,strut-radius)))))))

#+(or)
(-> skeletal-tpms-sdf (#.(cons 'member all-tpmss)
                         &key (:num-cells (real 0)) (:isovalue real) (:real-type t))
    (values function &optional))
#+(or)
(defun skeletal-tpms-sdf (kind &key (num-cells 1) (isovalue 0) (real-type 'real))
  (assert (subtypep real-type 'real) () "~S is not a subtype of REAL." real-type)
  (let* ((num-cells (coerce num-cells real-type))
         (isovalue (coerce isovalue (irrationalize-number-type real-type)))
         (fun (find-symbol (symbol-name kind) '#:sidifun/3d)))
    (nth-value 0 (compile nil `(lambda (x y z)
                                 (declare #+sbcl (sb-ext:muffle-conditions sb-ext:compiler-note)
                                          (optimize speed)
                                          (,real-type x y z))
                                 ;; Need to bind these so that VARIABLE-TYPE is able
                                 ;; to query their types.
                                 (let ((x (* x ,num-cells))
                                       (y (* y ,num-cells))
                                       (z (* z ,num-cells)))
                                   (declare (,real-type x y z))
                                   (/ (- (,fun x y z) ,isovalue)
                                      ,num-cells)))))))

#+(or)
(-> sheet-tpms-sdf (#.(cons 'member all-tpmss)
                      &key (:num-cells (real 0)) (:isovalue (real 0)) (:real-type t))
    (values function &optional))
#+(or)
(defun sheet-tpms-sdf (kind &key (num-cells 1) (isovalue 1/4) (real-type 'real))
  (assert (subtypep real-type 'real) () "~S is not a subtype of REAL." real-type)
  (let* ((num-cells (coerce num-cells real-type))
         (isovalue (coerce isovalue (irrationalize-number-type real-type)))
         (fun (find-symbol (symbol-name kind) '#:sidifun/3d)))
    (nth-value 0 (compile nil `(lambda (x y z)
                                 (declare #+sbcl (sb-ext:muffle-conditions sb-ext:compiler-note)
                                          (optimize speed)
                                          (,real-type x y z))
                                 ;; Need to bind these so that VARIABLE-TYPE is able
                                 ;; to query their types.
                                 (let ((x (* x ,num-cells))
                                       (y (* y ,num-cells))
                                       (z (* z ,num-cells)))
                                   (declare (,real-type x y z))
                                   (let ((f (,fun x y z)))
                                     ;; c1 < f < c2 => { c1 - f < 0
                                     ;;                { f - c2 < 0
                                     (/ (max (- (- ,isovalue) f) (- f ,isovalue))
                                        ,num-cells))))))))

#+(or)
(-> double-tpms-sdf (#.(cons 'member all-tpmss)
                       &key (:num-cells (real 0)) (:isovalue1 real) (:isovalue2 real) (:real-type t))
    (values function &optional))
#+(or)
(defun double-tpms-sdf (kind &key (num-cells 1) (isovalue1 -1/4) (isovalue2 1/4) (real-type 'real))
  (assert (subtypep real-type 'real) () "~S is not a subtype of REAL." real-type)
  (assert (<= isovalue1 isovalue2) () "Double TPMS lower isovalue ~A exceeds upper isovalue ~A."
          isovalue1 isovalue2)
  (let* ((num-cells (coerce num-cells real-type))
         (isovalue1 (coerce isovalue1 (irrationalize-number-type real-type)))
         (isovalue2 (coerce isovalue2 (irrationalize-number-type real-type)))
         (fun (find-symbol (symbol-name kind) '#:sidifun/3d)))
    (nth-value 0 (compile nil `(lambda (x y z)
                                 (declare #+sbcl (sb-ext:muffle-conditions sb-ext:compiler-note)
                                          (optimize speed)
                                          (,real-type x y z))
                                 ;; Need to bind these so that VARIABLE-TYPE is able
                                 ;; to query their types.
                                 (let ((x (* x ,num-cells))
                                       (y (* y ,num-cells))
                                       (z (* z ,num-cells)))
                                   (declare (,real-type x y z))
                                   (let ((f (,fun x y z)))
                                     ;; c1 < f < c2 => { c1 - f < 0
                                     ;;                { f - c2 < 0
                                     (/ (max (- ,isovalue1 f) (- f ,isovalue2))
                                        ,num-cells))))))))

#+(or)
(-> cellular-solid-sdf (#.(cons 'member (append all-strut-cellular-solids))
                        &rest t &key &allow-other-keys)
    (values function &optional))
#+(or)
(defun cellular-solid-sdf (kind &rest args &key &allow-other-keys)
  (case kind
    (#.all-strut-cellular-solids (apply #'strut-cellular-solid-sdf kind args))))

;;;** Tests

#+(or)
(progn
  (defvar *g*)
  (setf *g* (cellular-solid-sdf :i-lattice :num-cells 2 :real-type 'double-float))
  (disassemble *g*))

#+(or)
(progn
  (irrationalize-number-type 'integer)
  (irrationalize-number-type 'double-float)
  (irrationalize-number-type '(complex rational))
  (irrationalize-number-type 'complex)
  (irrationalize-number-type '(complex))
  (irrationalize-number-type 'number))

;;; FIXME AHH for numbers, in const things, need to use = not eql, because
;;; (= 0 0d0) T but (eql 0 0d0) NIL.

;;; FIXME in other places where compiler macros expand inline,
;;; I could just call it itself, like in define-function-and-compiler-macro.

;;; !!! hmm, maybe should use :number-type instead of :scalar-type.
;;; since real-type and complex-type are the same names as CL.
;;; FIXME!!
;;; Should do division, not multiplication.
;;; Doing (/ (sqrt 3)) causes a loss of precision in the result.
;;; You want to fuse as many operations as possible.
;;; So in fact, it would be more precise to divide by the sqrt at the end
;;; of the min/max stuff.
;;;
;;; SBCL will optimize if it can find a perfect reciprocal.

;;;* Tasks
;;;** Short term
;;; TODO optimize in cross product mult the multiplications by 1 and -1.
;;;    (could also optimize in the cellular-solid-sdf functions)
;;; TODO optimize fround (it's not getting optimized).
;;; And check all the functions to see if they're getting optimized.
;;; TODO Allow a shift (so that they can be offset in the starting point). Is this the phase shift of TPMSs?
;;;
;;; TODO Check if the strut celids need scaling.
;;; I tried quickly to see, and it's not clear if it does.
;;;
;;; TODO Rename 'regular and sheet' from my 2023.org to 'skeletal and sheet', for the
;;; solid network TPMSs.
;;;
;;;** Medium term
;;; TODO Add mgl-pax for documentation
;;; TODO General cleanup
;;; TODO Cleanup loose leaves regarding this package
;;; TODO Test variations of isovalue in strut and sheet SDFs to see what to choose for the sheet (the parameters)
;;; (asli seems to use isovalue width but only one side.
;;; so what I was doing before, actually -> -c < f < c.
;;; we could just get a double isovalue,
;;; so polygonize takes an isovalue.)
;;;
;;; TODO Find a better strut radius default.
;;; It should be a ratio of the cell size, otherwise you constantly need
;;; to set it when you change num-cells.
;;; Maybe rename it to something else in that case.
;;;
;;; TODO Add axis-specific num-cells?
;;; How to do the scaling then?
;;; Some kind of average?
;;;
;;; TODO Smart default isovalue1 and isovalue2 in double-sheet-tpms?
;;; For example, if one is provided, the other is automatically set as in sheet-tpms-sdf.
;;; Or whichever one is not set defaults to 0, or something.
;;; Or maybe sheet-tpms-sdf and double-tpms-sdf should be the same function and take
;;; isovalue, isovalue1 and isovalue2.
;;; That could be bug-prone, though.
;;;
;;; TODO Combine SDFs in ISORFGEN/SDF.
;;; (make-sdf `(intersection ,(cellular-solid-sdf :gyroid)
;;;                          ,(mesh-sdf path)))
;;;
;;;** Long term
;;; TODO Should I drop isovalue from polygonize?
;;; TODO Default isovalue good?
;;; TODO Better name for num-cells?
;;; Array-number?
;;;
;;; If ever I export the low-level functions, i.e., not the lambda makers,
;;; rename the current ones to have a % prefix, and possibly define them with
;;; DEFINE-TPMS and DEFINE-STRUT-CELLULAR-SOLID.

;;; Bugs in SERAPEUM:PARSE-FLOAT: type overrides the exponent marker.
;;; Doesn't return the offset reached.
;;; With junk allowed, returns 0 on completely invalid input.
;;; Also, it accepts .
;;; for 0 and +--++-+- for exponent sign.
;;; It's basically not very robust.

;;;** Previously cesogen/all.lisp

;;; TODO Hash table? I would like the functions to be macroexpanded though.
(defvar *sdf-functions*
  `(("sphere" . sphere)
    ("cylinder" . cylinder)
    ("box" . box)
    ("tpms.gyroid" . gyroid)            ; G alias?
    ("tpms.d" . d-surface)
    ("tpms.p" . p-surface)
    ("tpms.iwp" . iwp-surface)
    ("tpms.neovius" . neovius)          ; C(P) alias?
    ("tpms.cy" . cy-surface)
    ("tpms.lidinoid" . lidinoid)        ; L alias?
    ("tpms.octo" . octo-surface)
    ("tpms.frd" . frd-surface)
    ("tpms.s" . s-surface)
    ("tpms.ppcp" . p+cp-surface)
    ("tpms.splitp" . split-p)
    ("tpms.f" . f-surface)
    ("tpms.cd" . cd-surface)
    ("tpms.gp" . gp-surface)
    ("tpms.gp2" . gp2-surface)
    ("tpms.dp" . dp-surface)
    ("tpms.k" . k-surface)
    ("tpms.cs" . cs-surface)
    ("tpms.y" . y-surface)
    ("tpms.pmy" . pmy-surface)
    ("tpms.cpmy)" . cpmy-surface)
    ("tpms.ci2yss" . c-i2-y**-surface)
    ("tpms.w" . w-surface)
    ("tpms.qs" . q*-surface)
    ("tpms.cg" . cg-surface)
    ("tpms.slottedp" . slotted-p)))

;;; Unary on SDF and no extra argument.
(defvar *sdf-nilary-operations*
  `(("complement" . complement)))

;;; Unary on SDF and single extra argument.
(defvar *sdf-unary-operations*
  `(("offset" . offset)
    ("shell" . shell)
    ("move" . move)
    ("scale" . scale)
    ("rotate" . rotate)
    ("orient" . orient)
    ;; ("equation" . equation)
    ))

;;; Binary on SDFs and no extra argument.
(defvar *sdf-binary-operations*
  `(("union" . union)
    ("intersection" . intersection)
    ("difference" . difference)))

(defun parse-number* (string)
  (handler-case (eval (parse-arithmetic string))
    (error ()
      (error "~S is not a number." string))))

(defun parse-vector (string &optional (length 3))
  (let ((v (map 'vector #'parse-number* (uiop:split-string string :separator '(#\,)))))
    (unless (= (length v) length)
      (let ((diff (- (length v) length)))
        (error "~S has ~A too ~:[few~;many~] components."
               string (abs diff) (plusp diff))))
    v))

(defun parse-operation-arguments (string)
  (if (find #\, string) ; FIXME This will break when multiple-argument functions are added.
      (parse-vector string 3)
      (parse-number* string)))

(defun evaluate-bounding-box (operation)
  (labels ((min* (a b)
             (let ((a1 (if (listp a) (first a) a))
                   (b1 (if (listp b) (first b) b)))
               (cond ((eq a1 :-infinity) a)
                     ((eq a1 :+infinity) b)
                     ((eq b1 :-infinity) b)
                     ((eq b1 :+infinity) a)
                     ((< a1 b1) a)
                     (t b))))
           (max* (a b)
             (let ((a1 (if (listp a) (first a) a))
                   (b1 (if (listp b) (first b) b)))
               (cond ((eq a1 :-infinity) b)
                     ((eq a1 :+infinity) a)
                     ((eq b1 :-infinity) a)
                     ((eq b1 :+infinity) b)
                     ((> a1 b1) a)
                     (t b))))
           ;; TODO (arithmetic-op #'+ ...), etc., that deals with
           ;; infinity.
           (add-scalar (number scalar)
             (typecase number
               (number (+ number scalar))
               (list (list (first number)
                           (+ (second number) scalar)))
               (t number)))
           (sub-scalar (number scalar)
             (add-scalar number (- scalar)))
           (mul-scalar (number scalar)
             (typecase number
               (number (* number scalar))
               (list (list (first number)
                           (* (second number) scalar)))
               (t number)))
           (complement-lower (number)
             (typecase number
               (number (list :-infinity number))
               (list (second number))
               (t number)))
           (complement-upper (number)
             (typecase number
               (number (list :+infinity number))
               (list (second number))
               (t number)))
           (complement (a)
             (vector (complement-lower (aref a 0))
                     (complement-lower (aref a 1))
                     (complement-lower (aref a 2))
                     (complement-upper (aref a 3))
                     (complement-upper (aref a 4))
                     (complement-upper (aref a 5))))
           (min/boolean (a b)
             (if (and (listp a) (listp b))
                 (list (min* (first a) (first b))
                       (max (second a) (second b)))
                 (min* a b)))
           (max/boolean (a b)
             (if (and (listp a) (listp b))
                 (list (max* (first a) (first b))
                       (min (second a) (second b)))
                 (max* a b)))
           ;; FIXME For union and intersection, I think we need to do
           ;; one for the num, and the inverse for the possible
           ;; infinity.
           ;; E.g., for intersection, need to intersect the infs and
           ;; union the underlying nums.
           ;; But the idea being mainly if both are complemented.
           ;; Otherwise I think it might be correct already.
           (union* (a b)
             (vector (min/boolean (aref a 0) (aref b 0))
                     (min/boolean (aref a 1) (aref b 1))
                     (min/boolean (aref a 2) (aref b 2))
                     (max/boolean (aref a 3) (aref b 3))
                     (max/boolean (aref a 4) (aref b 4))
                     (max/boolean (aref a 5) (aref b 5))))
           (intersection* (a b)
             (vector (max/boolean (aref a 0) (aref b 0))
                     (max/boolean (aref a 1) (aref b 1))
                     (max/boolean (aref a 2) (aref b 2))
                     (min/boolean (aref a 3) (aref b 3))
                     (min/boolean (aref a 4) (aref b 4))
                     (min/boolean (aref a 5) (aref b 5))))
           (difference (a b)
             (intersection* a (complement b)))
           ;; FIXME Is this correct?
           ;; For the scalar change, but also, and more importantly, for
           ;; infinities.
           (shell (a thickness)
             (vector (sub-scalar (aref a 0) (/ thickness 2))
                     (sub-scalar (aref a 1) (/ thickness 2))
                     (sub-scalar (aref a 2) (/ thickness 2))
                     (add-scalar (aref a 3) (/ thickness 2))
                     (add-scalar (aref a 4) (/ thickness 2))
                     (add-scalar (aref a 5) (/ thickness 2))))
           (move (a offset)
             (vector (add-scalar (aref a 0) (aref offset 0))
                     (add-scalar (aref a 1) (aref offset 1))
                     (add-scalar (aref a 2) (aref offset 2))
                     (add-scalar (aref a 3) (aref offset 0))
                     (add-scalar (aref a 4) (aref offset 1))
                     (add-scalar (aref a 5) (aref offset 2))))
           ;; FIXME The SDF scale operation multiplies the result of the
           ;; SDF.
           ;; Do I need to do that here?
           ;;
           ;; bauble.studio/help mentions that its scale distorts the
           ;; smallest component of the vector.
           ;; So maybe I should change it here too.
           (scale (a factor)
             (if (vectorp factor)
                 (vector (mul-scalar (aref a 0) (aref factor 0))
                         (mul-scalar (aref a 1) (aref factor 1))
                         (mul-scalar (aref a 2) (aref factor 2))
                         (mul-scalar (aref a 3) (aref factor 0))
                         (mul-scalar (aref a 4) (aref factor 1))
                         (mul-scalar (aref a 5) (aref factor 2)))
                 (vector (mul-scalar (aref a 0) factor)
                         (mul-scalar (aref a 1) factor)
                         (mul-scalar (aref a 2) factor)
                         (mul-scalar (aref a 3) factor)
                         (mul-scalar (aref a 4) factor)
                         (mul-scalar (aref a 5) factor))))
           (min/rotate (initial-lower initial-upper number &rest numbers)
             (let ((min (reduce #'min numbers :initial-value number)))
               (if (or (listp initial-lower) (listp initial-upper))
                   (list :-infinity min) min)))
           (max/rotate (initial-lower initial-upper number &rest numbers)
             (let ((max (reduce #'max numbers :initial-value number)))
               (if (or (listp initial-lower) (listp initial-upper))
                   (list :+infinity max) max)))
           (rotate (a axis angle)
             ;; Checking if the angle is a multiple of pi/2 is risky,
             ;; and anyway the result will most likely be boxed at the
             ;; end.
             ;; But we are already checking for 0, maybe a threshold a
             ;; few times the appropriate FLOAT-EPSILON would be
             ;; sufficient.
             ;;
             ;; If we do that, then we could also store the rotation of
             ;; an infinity or complemented bounding box, and if the
             ;; final rotation (after several rotations) ends up being a
             ;; multiple of pi/2 we could compute it.
             (when (every #'zerop axis)
               (error "Cannot rotate about the zero vector."))
             (when (zerop angle)
               (return-from rotate a))
             (let ((x-axis-p (and (zerop (aref axis 1)) (zerop (aref axis 2))))
                   (y-axis-p (and (zerop (aref axis 0)) (zerop (aref axis 2))))
                   (z-axis-p (and (zerop (aref axis 0)) (zerop (aref axis 1)))))
               (cond
                 ((some #'keywordp a)
                  (cond
                    (x-axis-p (vector (aref a 0) :-infinity :-infinity (aref a 3) :+infinity :+infinity))
                    (y-axis-p (vector :-infinity (aref a 1) :-infinity :+infinity (aref a 4) :+infinity))
                    (z-axis-p (vector :-infinity :-infinity (aref a 2) :+infinity :+infinity (aref a 5)))
                    (t (vector :-infinity :-infinity :-infinity :+infinity :+infinity :+infinity))))
                 (t
                  (let* ((l (map 'vector (lambda (x) (if (listp x) (second x) x)) (subseq a 0 3)))
                         (u (map 'vector (lambda (x) (if (listp x) (second x) x)) (subseq a 3)))
                         (p0 l)
                         (p1 (vector (aref u 0) (aref l 1) (aref l 2)))
                         (p2 (vector (aref l 0) (aref u 1) (aref l 2)))
                         (p3 (vector (aref u 0) (aref u 1) (aref l 2)))
                         (p4 (vector (aref l 0) (aref l 1) (aref u 2)))
                         (p5 (vector (aref u 0) (aref l 1) (aref u 2)))
                         (p6 (vector (aref l 0) (aref u 1) (aref u 2)))
                         (p7 u))
                    (cond
                      (x-axis-p
                       (protate/x-into p0 angle)
                       (protate/x-into p1 angle)
                       (protate/x-into p2 angle)
                       (protate/x-into p3 angle)
                       (protate/x-into p4 angle)
                       (protate/x-into p5 angle)
                       (protate/x-into p6 angle)
                       (protate/x-into p7 angle)
                       (vector (aref a 0)
                               (min/rotate (aref a 1) (aref a 4) (aref p0 1) (aref p1 1) (aref p2 1) (aref p3 1) (aref p4 1) (aref p5 1) (aref p6 1) (aref p7 1))
                               (min/rotate (aref a 2) (aref a 5) (aref p0 2) (aref p1 2) (aref p2 2) (aref p3 2) (aref p4 2) (aref p5 2) (aref p6 2) (aref p7 2))
                               (aref a 3)
                               (max/rotate (aref a 1) (aref a 4) (aref p0 1) (aref p1 1) (aref p2 1) (aref p3 1) (aref p4 1) (aref p5 1) (aref p6 1) (aref p7 1))
                               (max/rotate (aref a 2) (aref a 5) (aref p0 2) (aref p1 2) (aref p2 2) (aref p3 2) (aref p4 2) (aref p5 2) (aref p6 2) (aref p7 2))))
                      (y-axis-p
                       (protate/y-into p0 angle)
                       (protate/y-into p1 angle)
                       (protate/y-into p2 angle)
                       (protate/y-into p3 angle)
                       (protate/y-into p4 angle)
                       (protate/y-into p5 angle)
                       (protate/y-into p6 angle)
                       (protate/y-into p7 angle)
                       (vector (min/rotate (aref a 0) (aref a 3) (aref p0 0) (aref p1 0) (aref p2 0) (aref p3 0) (aref p4 0) (aref p5 0) (aref p6 0) (aref p7 0))
                               (aref a 1)
                               (min/rotate (aref a 2) (aref a 5) (aref p0 2) (aref p1 2) (aref p2 2) (aref p3 2) (aref p4 2) (aref p5 2) (aref p6 2) (aref p7 2))
                               (max/rotate (aref a 0) (aref a 3) (aref p0 0) (aref p1 0) (aref p2 0) (aref p3 0) (aref p4 0) (aref p5 0) (aref p6 0) (aref p7 0))
                               (aref a 4)
                               (max/rotate (aref a 2) (aref a 5) (aref p0 2) (aref p1 2) (aref p2 2) (aref p3 2) (aref p4 2) (aref p5 2) (aref p6 2) (aref p7 2))))
                      (z-axis-p
                       (protate/z-into p0 angle)
                       (protate/z-into p1 angle)
                       (protate/z-into p2 angle)
                       (protate/z-into p3 angle)
                       (protate/z-into p4 angle)
                       (protate/z-into p5 angle)
                       (protate/z-into p6 angle)
                       (protate/z-into p7 angle)
                       (vector (min/rotate (aref a 0) (aref a 3) (aref p0 0) (aref p1 0) (aref p2 0) (aref p3 0) (aref p4 0) (aref p5 0) (aref p6 0) (aref p7 0))
                               (min/rotate (aref a 1) (aref a 4) (aref p0 1) (aref p1 1) (aref p2 1) (aref p3 1) (aref p4 1) (aref p5 1) (aref p6 1) (aref p7 1))
                               (aref a 2)
                               (max/rotate (aref a 0) (aref a 3) (aref p0 0) (aref p1 0) (aref p2 0) (aref p3 0) (aref p4 0) (aref p5 0) (aref p6 0) (aref p7 0))
                               (max/rotate (aref a 1) (aref a 4) (aref p0 1) (aref p1 1) (aref p2 1) (aref p3 1) (aref p4 1) (aref p5 1) (aref p6 1) (aref p7 1))
                               (aref a 5)))
                      (t
                       (protate-into p0 axis angle)
                       (protate-into p1 axis angle)
                       (protate-into p2 axis angle)
                       (protate-into p3 axis angle)
                       (protate-into p4 axis angle)
                       (protate-into p5 axis angle)
                       (protate-into p6 axis angle)
                       (protate-into p7 axis angle)
                       (vector (min/rotate (aref a 0) (aref a 3) (aref p0 0) (aref p1 0) (aref p2 0) (aref p3 0) (aref p4 0) (aref p5 0) (aref p6 0) (aref p7 0))
                               (min/rotate (aref a 1) (aref a 4) (aref p0 1) (aref p1 1) (aref p2 1) (aref p3 1) (aref p4 1) (aref p5 1) (aref p6 1) (aref p7 1))
                               (min/rotate (aref a 2) (aref a 5) (aref p0 2) (aref p1 2) (aref p2 2) (aref p3 2) (aref p4 2) (aref p5 2) (aref p6 2) (aref p7 2))
                               (max/rotate (aref a 0) (aref a 3) (aref p0 0) (aref p1 0) (aref p2 0) (aref p3 0) (aref p4 0) (aref p5 0) (aref p6 0) (aref p7 0))
                               (max/rotate (aref a 1) (aref a 4) (aref p0 1) (aref p1 1) (aref p2 1) (aref p3 1) (aref p4 1) (aref p5 1) (aref p6 1) (aref p7 1))
                               (max/rotate (aref a 2) (aref a 5) (aref p0 2) (aref p1 2) (aref p2 2) (aref p3 2) (aref p4 2) (aref p5 2) (aref p6 2) (aref p7 2))))))))))
           (orient (a axis)
             (when (every #'zerop axis)
               (error "Cannot orient along the zero vector."))
             (rotate a
                     (multiple-value-bind (u v w)
                         (cross/zp (aref axis 0) (aref axis 1) (aref axis 2))
                       (make-array 3 :initial-contents (list u v w)))
                     (angle-between/z (aref axis 0) (aref axis 1) (aref axis 2))))
           (recur (operation)
             (cond
               ((vectorp operation)
                operation)
               (t
                (ecase (first operation)
                  (complement
                   (assert (null (rest (rest operation))))
                   (complement (recur (second operation))))
                  (union
                   (reduce #'union* (mapcar #'recur (rest operation))))
                  (intersection
                   (reduce #'intersection* (mapcar #'recur (rest operation))))
                  (difference
                   (reduce #'difference (mapcar #'recur (rest operation))))
                  ;; FIXME This should actually change it sometimes.
                  ;; E.g., sphere changes the radius.
                  (offset
                   (let ((offset (third operation)))
                     (declare (ignore offset))
                     (assert (null (rest (rest (rest operation)))))
                     (recur (second operation))))
                  (shell
                   (let ((thickness (third operation)))
                     (assert (not (null thickness)))
                     (assert (null (rest (rest (rest operation)))))
                     (shell (recur (second operation)) thickness)))
                  (move
                   (let ((offset (third operation)))
                     (assert (not (null offset)))
                     (assert (null (rest (rest (rest operation)))))
                     (move (recur (second operation)) offset)))
                  (scale
                   (let ((factor (third operation)))
                     (assert (not (null factor)))
                     (assert (null (rest (rest (rest operation)))))
                     (scale (recur (second operation)) factor)))
                  (rotate
                   (let ((axis (third operation))
                         (angle (fourth operation)))
                     (assert (not (null axis)))
                     (assert (not (null angle)))
                     (assert (null (rest (rest (rest (rest operation))))))
                     (rotate (recur (second operation)) axis angle)))
                  (orient
                   (let ((axis (third operation)))
                     (assert (not (null axis)))
                     (assert (null (rest (rest (rest operation)))))
                     (orient (recur (second operation)) axis))))))))
    (let ((result (recur operation)))
      (assert (= 6 (length result)))
      (loop for number across result do
        (etypecase number
          ((or number (member :-infinity :+infinity)))
          (list
           (assert (typep (first number) '(member :-infinity :+infinity)))
           (assert (null (rest (rest number)))))))
      result)))

;;; FIXME Test with scale 0, etc. and negative scale factors.
#+(or)
(progn
  (evaluate-bounding-box `(intersection #(1 1 1 3 3 3) #(2 2 1 3 4 3)))
  ;; If a -infinity is above or a +infinity below, then there is no
  ;; remaining shape.
  ;; If any infinity (that is valid) is present, then need to rely on -b.
  (evaluate-bounding-box `(intersection #(1 :-infinity 1 3 3 3) #(2 2 1 3 :+infinity 3)))
  (evaluate-bounding-box `(complement (union #(1 :-infinity 1 3 3 3) #(2 2 1 3 :+infinity 3))))
  (evaluate-bounding-box `(union #(1 :-infinity 1 3 3 3) #(2 2 1 3 :+infinity 3)))
  (evaluate-bounding-box `(complement #(0 0 0 1 1 1)))
  (evaluate-bounding-box `(complement (intersection (complement #(2 2 2 3 3 3)) (complement #(0 0 0 1 1 1))))) ; GOOD, result should be a union
  (evaluate-bounding-box `(complement (intersection (complement #(2 2 2 3 3 3)) #(0 0 0 1 1 1)))) ; GOOD
  (evaluate-bounding-box `(intersection (complement #(2 2 2 3 3 3)) (complement #(0 0 0 1 1 1))))
  (evaluate-bounding-box `(union #(2 2 2 3 3 3) #(0 0 0 1 1 1)))
  (evaluate-bounding-box `(complement (union (complement #(2 2 2 3 3 3)) (complement #(0 0 0 1 1 1))))) ; GOOD, result should be empty
  (evaluate-bounding-box `(union (complement #(2 2 2 3 3 3)) (complement #(0 0 0 1 1 1))))
  (evaluate-bounding-box `(intersection #(2 2 2 3 3 3) #(0 0 0 1 1 1)))
  (evaluate-bounding-box `(complement (complement #(0 0 0 1 1 1))))
  (evaluate-bounding-box `(scale (move #(0 0 0 1 1 1) #(1 2 3)) #(2 2 2)))
  ;; Rotations
  (evaluate-bounding-box `(rotate #(0 0 0 1 1 1) #(0 0 1) ,pi))
  (evaluate-bounding-box `(rotate #(0 :-infinity 0 1 :+infinity 1) #(3 0 0) 2.34))
  (evaluate-bounding-box `(rotate #(-1 -1 -1 1 1 1) #(3 0 0) ,(/ pi 4)))
  (evaluate-bounding-box `(complement (rotate (complement #(-1 -1 -1 1 1 1)) #(3 0 0) ,(/ pi 4))))

  (evaluate-bounding-box `(orient #(0 0 0 1 1 1) #(0 0 1)))

  (evaluate-bounding-box `(orient #(-1 -3 -6 1 3 6) #(1 0 0)))

  (evaluate-bounding-box `(move #(-1 -1 -1 1 1 1) #(1 1 1)))

  nil)

;;; The DSL is something like:
;;;
;;;   SDF(name, file or equation) [op arg ...]
;;;   ...
;;;   boolean op
;;;
;;; TODO Add aliases?
;;; May as well use c(y), since need to escape asterisks anyway.
;;;
;;; Hmm, can just start with implicit intersection, since that's what I'm
;;; doing for now.
;;; I can do the tests for the article with just that.
;;;
;;; Hmm, I can tokenize it, I guess?
;;;
;;; TODO More error checking for arguments to operations, etc.
;;; So that error messages are clearer.
(defun generate-sdf (args &optional explicit-bbox)
  (when (null args)
    (error "No SDF provided."))
  (let ((sdfs '())
        (sdfs-list '())
        (bboxes '())
        (*read-default-float-format* 'double-float))
    (labels ((peek () (first args))
             (consume () (pop args)))
      (loop for arg = (consume) while arg do
        (block nil
          (let ((f (cdr (assoc arg *sdf-functions* :test #'equal))))
            (when f
              (push `(function ,f) sdfs)
              (push arg sdfs-list)
              (when (null explicit-bbox)
                (cond ((equal arg "sphere") ; 1-sphere of 2-norm
                       (push #(-1 -1 -1 1 1 1) bboxes))
                      ((equal arg "cylinder")
                       (push #(-1 -1 :-infinity 1 1 :+infinity) bboxes))
                      ((equal arg "box") ; 1-sphere of infinity norm
                       (push #(-1 -1 -1 1 1 1) bboxes))
                      ;; Cannot guess.
                      (t (push #(:-infinity :-infinity :-infinity
                                 :+infinity :+infinity :+infinity)
                               bboxes))))
              (return)))
          (let ((op (cdr (assoc arg *sdf-nilary-operations* :test #'equal))))
            (when op
              (when (null sdfs)
                (error "No SDFs to apply ~S to." op))
              (push (list op (pop sdfs)) sdfs)
              (push (list op (pop sdfs-list)) sdfs-list)
              (when (null explicit-bbox)
                (push (list op (pop bboxes)) bboxes))
              (return)))
          (let ((op (cdr (assoc arg *sdf-unary-operations* :test #'equal))))
            (when op
              (when (null sdfs)
                (error "No SDFs to apply ~S to." op))
              ;; TODO Better way to detect argument type, for example by
              ;; knowing how many arguments the operation takes.
              ;; This here prevents good error messages.
              ;; For example 1+x which looks like it would be a number
              ;; is detected as not, then the error message is just
              ;; invalid number of arguments.
              (multiple-value-bind (args raw-args)
                  (loop for raw-arg = (peek)
                        collect (handler-case (parse-operation-arguments raw-arg)
                                  (error ()
                                    (loop-finish)))
                          into args
                        collect raw-arg into raw-args
                        do (consume)
                        finally (return (values args raw-args)))
                (push (list* op (pop sdfs) args) sdfs)
                (push (list* op (pop sdfs-list) raw-args) sdfs-list)
                (when (null explicit-bbox)
                  (push (list* op (pop bboxes) args) bboxes)))
              (return)))
          (let ((op (cdr (assoc arg *sdf-binary-operations* :test #'equal))))
            (when op
              (when (null sdfs)
                (error "No SDFs to apply ~S to." op))
              (when (null (rest sdfs))
                (error "Only one SDF to apply ~S to." op))
              (let ((op (intern (string-upcase arg) '#:cesogen/all)))
                (push (let ((b (pop sdfs))
                            (a (pop sdfs)))
                        (list op a b))
                      sdfs)
                (push (let ((b (pop sdfs-list))
                            (a (pop sdfs-list)))
                        (list op a b))
                      sdfs-list)
                (when (null explicit-bbox)
                  (push (let ((b (pop bboxes))
                              (a (pop bboxes)))
                          (list op a b))
                        bboxes)))
              (return)))
          (when (equal arg "equation")
            (let ((arg (consume)))
              (when (null arg)
                (error "Equation operation is missing its argument."))
              (push (equation arg) sdfs)
              (push arg sdfs-list)
              ;; Do not bother trying to detect the bounding box of an
              ;; arbitrary equation.
              (push #(:-infinity :-infinity :-infinity
                      :+infinity :+infinity :+infinity)
                    bboxes))
            (return))
          (when (equal arg "file")
            (let ((arg (consume)))
              (when (null arg)
                (error "File operation is missing its argument."))
              (let ((type (pathname-type arg)))
                (cond ((null type)
                       (error "Format of mesh ~S is undetermined." arg))
                      ((let ((ext (string-downcase (pathname-type arg))))
                         (not (or (equal ext "obj")
                                  (equal ext "off")
                                  (equal ext "ply")
                                  (equal ext "stl"))))
                       (error "Format of mesh ~S is unsupported." arg))))
              (let ((mesh (serdes:deserialize (pathname arg))))
                (push (proximity:distance-function mesh) sdfs)
                (push arg sdfs-list)
                (when (null explicit-bbox)
                  (push (mesh:bounds mesh) bboxes))))
            (return))
          (error "Argument ~S is indeterminate." arg)))
      (unless (endp (rest sdfs))
        (error "Stack left with ~D SDFs." (length sdfs)))
      (values (eval `(make-sdf ,(first sdfs)))
              (if (null explicit-bbox)
                  (evaluate-bounding-box (first bboxes))
                  explicit-bbox)
              (first sdfs-list)))))

;;; FIXME Name it compile-sdf I guess.
;;; FIXME Should generate-sdf really return the boxes?
;;; Where better can the parsing go?

#+(or)
(progn
  (make-sdf (intersection #'gyroid #'box))
  (disassemble (make-sdf #'gyroid))
  (disassemble (lambda (p)
                 (declare (optimize speed) ((simple-array double-float (3)) p))
                 (gyroid p)))
  (disassemble (make-sdf #'box))
  (disassemble (make-sdf (intersection #'gyroid #'box)))
  (disassemble (generate-sdf '("gyroid" "box")))
  (generate-sdf '("box"))
  (disassemble (generate-sdf '("box" "gyroid")))
  (generate-sdf '("d" "box" "move" "1,2,3" "intersection"))
  (generate-sdf '("/home/paul/polymtl/scratch/cesogen/bunny.stl"))
  ;; FIXME fails
  (generate-sdf '("d" "gyroid" "move" "1,1,1" "intersection" "rotate" "1,0,0" "1.2")))

;;; the problem is we have extended it by one, no?
;;; but wait, I put random values there anyway...
;;;
;;; aha, the problem is we mult instead of adding the spacing each time.
;;; need to add it in the same way.
;;;
;;; but further optimization: just use the precalculated values.
;;; i.e., signed-distance.
;;; so that in contour, if we give an array of values, they are assumed to follow the grid provided.
;;; I always need to provide a grid anyway (though in the future I could possibly
;;; choose the resolution per stl, like bunny.stl samples 30,30,30).
;;; so signed-distance-function is actually useless.
;;;
;;; Priorities for old trimesh implementation:
;;; TODO fix the wrong contour result.
;;; TODO Make sure contour succeeds with the same grid provided, that needs to be good.
;;; ok TODO take precalculated values in contour. Oh shoot, that means I need to combine the sdfs
;;; based on the grid....... UGHHHHH. that is not good. need to think about it.
;;; TODO throw error if point is out of bounds in signed-distance-function
;;;
;;;
;;;  Ok there's an off by one error happening here.
;;;  If we have 8 values, we can interpolate only one value.
;;;  Except if the bounds are the same.
;;;  We can check if the point is on the very edge.
;;;  Maybe a certain threshold?
;;;  Or in this case it would be exact.
;;;  But the point is, when we contour, we need to drop one extra.
;;;
;;; OK This actually runs, but gives the same result as below.
;;; So the solution to the out of bounds is to give an extra big one.
;;; But it should be possible to check if the value is identical and thus avoid this
;;; if I give the same grid.
;;; And then I can skip the interpolation too.
;;;
;;; Ok, trimesh is way too slow.
#+(or)
(let ((grid (make-uniform-mesh #(-95.3614d0 -59.3019d0 33.3985d0
                                 61.5441d0 61.8599d0 187.632d0)
                               :dimensions #(100 100 100))))
  (serdes:serialize
   (time
    (contour
     grid
     (generate-sdf '("/home/paul/polymtl/scratch/cesogen/bunny.stl"
                     ;; "gyroid" "scale" "100,100,100"
                     )
                   (make-uniform-mesh
                    (concatenate 'vector
                                 (map 'vector
                                      (lambda (l s) (- l s))
                                      (origin grid)
                                      (spacing grid))
                                 (map 'vector
                                      (lambda (u s) (+ u s))
                                      #(61.5441d0 61.8599d0 187.632d0)
                                      (spacing grid)))
                    :dimensions #(102 102 102)))))
   #p"/home/paul/polymtl/phd/cesogen/out.ply"))

#+(or)
;;; FIXME!!!!! Contour with vector code seems good, but this just gives a box.
(let ((grid (make-uniform-mesh #(-95.3614d0 -59.3019d0 33.3985d0
                                 61.5441d0 61.8599d0 187.632d0)
                               :dimensions #(20 20 20))))
  (serdes:serialize
   (time
    (contour
     grid
     (signed-distance
      #p"/home/paul/polymtl/scratch/cesogen/bunny.stl"
      (let* ((grid (make-uniform-mesh #(-95.3614d0 -59.3019d0 33.3985d0
                                        61.5441d0 61.8599d0 187.632d0)
                                      :dimensions #(20 20 20)))
             (origin (origin grid))
             (spacing (spacing grid))
             (dimensions (dimensions grid))
             (points (make-array (* (the fixnum
                                         (* (the fixnum
                                                 (* (aref dimensions 0)
                                                    (aref dimensions 1)))
                                            (aref dimensions 2)))
                                    3)
                                 :element-type 'double-float)))
        (declare ((simple-array double-float (3)) origin spacing)
                 ((simple-array a:array-length (3)) dimensions))
        (let ((i 0))
          (loop with z double-float = (aref origin 2) repeat (aref dimensions 2) do
            (loop with y double-float = (aref origin 1) repeat (aref dimensions 1) do
              (loop with x double-float = (aref origin 0) repeat (aref dimensions 0) do
                (setf (aref points i) x) (incf i)
                (setf (aref points i) y) (incf i)
                (setf (aref points i) z) (incf i)
                (incf x (aref spacing 0)))
              (incf y (aref spacing 1)))
            (incf z (aref spacing 2))))
        points))))
   #p"/home/paul/polymtl/phd/cesogen/out.ply"))

#+(or)
(serdes:serialize
 (contour (make-uniform-mesh #(0 0 0 1 1 1) :dimensions #(40 40 40))
          (generate-sdf '("d" "gyroid" "move" "1,1,1" "intersection" "rotate" "1,0,0" "1.2")))
 #p"/home/paul/polymtl/phd/cesogen/out.stl")

#+(or)
(benchmark:with-timing (10)
  (serdes:serialize
   (contour (make-uniform-mesh #(-95.3614d0 -59.3019d0 33.3985d0
                                 61.5441d0 61.8599d0 187.632d0)
                               :dimensions #(50 50 50))
            (generate-sdf '("/home/paul/polymtl/scratch/cesogen/bunny.stl"
                            "gyroid" "scale" "100,100,100")))
   #p"/home/paul/polymtl/phd/cesogen/out.stl"))

;;; Urgent stuff:
;;; 0.3 marching cubes, lewiner or paul bourke.
;;; 0.4 stl read/write port and clean up.
;;; 0.4 fixup the doc with the internal packages of cesogen
;;; 0.5 clean up comments, APIs and final touchups. If i have time, i.e., as last, add ply support.
;;;     But that can always be added after the article is published, really.
;;;     Maybe I could try adding marching cubes...
;;; 2. Take the least amount of stuff needed from isorfgen, so I can reduce the pack size.
;;; 3. doc, including what deps are needed, and how to build with lisp. should probably ask bruno to do it once before submitting the article, to ensure the process is sort of smooth.
;;;    Then I could pack just cesogen, and expect python etc. to be available maybe.
;;; - detect default bounding box from largest (or smallest) stl, or from input args.
;;; - @file to store sdfs in files. (could mention this as user-configurable database of functions in article.)
;;;   so hmm, I can store existing sdfs in files, or can just use @.
;;;   but then what about stls?
;;;   oh, if extension.
;;;
;;; - better detection of arg types. put in the parsing syntax to expect what and how many.
;;;
;;; - use actual make-sdf for higher performance.
;;;   and test the difference in performance. (if the equation compiler gets good enough, we could provide
;;;   default implementations of the default surfaces in config files instead of directly from sd3, no?)
;;;
;;; Document that for leading minus, just use -- or 0-...
;;;
;;; -----
;;; way future:
;;; - use deploy for deploying. need to have sbcl installed without guix.
;;; - replicate args to vectors? Need to detect which functions take vectors,
;;;   but is it a logical operation, to replicate the components?
;;; - variables in the numbers.
;;; - cache the sdfs?
;;; - user-database which fetches unknown names in the config dir instead of requiring @file.
;;; - provide hypot, norm, cross, etc., maybe, in equation compiler so that users can implement their own SDFs with those.

;;; TODO Better name for :samples/:resolution?
;;; TODO --list-sdfs
;;; TODO Hmm, if sd3:make-sdf operations are prefixed, then there's no
;;; need for sd3:identity, no?
;;; TODO Default samples?
;;; Good name for it?
;;; TODO Use meshio instead of stl reader, convert directly to numpy
;;; arrays.
;;;
;;; NOTE Anyway I will do a final checkup before initial commit.
;;; Just make it run for now.

;;; generate-sdf eventually gets :backend.
;;; cesogen/wrappers will get asli, etc.
;;; those don't belong in sidifun, so cesogen is aptly named.

;;; https://github.com/rdeits/AdaptiveDistanceFields.jl seems interesting.
