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
  (:import-from #:pathname-utils)
  (:import-from #:introspect-environment)
  (:import-from #:mgl-pax #:defsection #:section #:macro)
  (:shadow #:identity #:union #:intersection #:complement #:boundp))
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
  (declare (real x1 y1 z1 x2 y2 z2))
  (values (- (* y1 z2) (* z1 y2))
          (- (* z1 x2) (* x1 z2))
          (- (* x1 y2) (* y1 x2))))

(declaim (inline cross/pz))
(defun cross/pz (x y z)
  "Return (X, Y, Z) cross (0, 0, 1) as multiple values."
  (declare (real x y z)
           (#+ecl ignorable #-ecl ignore z))
  (values y (- x) 0))

(declaim (inline cross/zp))
(defun cross/zp (x y z)
  "Return (0, 0, 1) cross (X, Y, Z) as multiple values."
  (declare (real x y z)
           (#+ecl ignorable #-ecl ignore z))
  (values (- y) x 0))

;;; TODO Should probably use HYPOT here too.
(declaim (inline cross-norm-squared))
(defun cross-norm-squared (x1 y1 z1 x2 y2 z2)
  "Return the squared norm of (X1, Y1, Z1) cross (X2, Y2, Z2)."
  (declare (real x1 y1 z1 x2 y2 z2))
  (multiple-value-bind (u v w) (cross x1 y1 z1 x2 y2 z2)
    (+ (* u u) (* v v) (* w w))))

(declaim (inline angle-between))
(defun angle-between (x1 y1 z1 x2 y2 z2)
  "Return the angle between (X1, Y1, Z1) and (X2, Y2, Z2)."
  (declare (real x1 y1 z1 x2 y2 z2))
  (acos (the (float -1.0 1.0) (/ (+ (* x1 x2) (* y1 y2) (* z1 z2))
                                 (sqrt (* (+ (* x1 x1) (* y1 y1) (* z1 z1))
                                          (+ (* x2 x2) (* y2 y2) (* z2 z2))))))))

(declaim (inline angle-between/z))
(defun angle-between/z (x y z)
  "Return the angle between (X, Y, Z) and (0, 0, 1)."
  (declare (real x y z))
  (acos (the (float -1.0 1.0) (/ z (sqrt (+ (* x x) (* y y) (* z z)))))))

;;;** SDF operations

;;; For move and scale is where the overhead of checking for the nop
;;; version might be greater than the actual operation, but only when
;;; calling this function in the general case.
;;; When within the SDF DSL, the non-point arguments are always
;;; constant.
;;; In other words, these operations are not necessarily generally
;;; applicable; they are just the style needed to define new operations
;;; in the DSL.
;;; Non-checking variants could be defined and then used in the actual
;;; operation part of the mutation-checking variants.
;;; Similar to how angle-between/z does not check for any mutation, as
;;; it is a helper in these operations.
;;;
;;; Then again, these may not be so useful as a separate library,
;;; because a 3d-math library could benefit from SIMD, etc., which I am
;;; not currently going to do.
;;; But... if users want to define their own operations, these would be
;;; convenient.
;;; Maybe I should extract them anyway.
;;;
;;; Bah, but pscale is really specific to here, where it can take a
;;; scalar or a vector, whereas normally such an feature might not be
;;; desired.
;;;
;;; The inverse operations are used for operating on SDFs, because the
;;; point has to be operated on in inverse to apply the standard
;;; operation to the function.
;;; Note that the identity operation has to be the standard one for both
;;; kinds of operations.
;;; This isn't an issue for any of the operations outside of orient,
;;; though, because nothing would really change, except possibly error
;;; messages, e.g., for scaling by 0, though for that specific case, we
;;; just signal the error in the standard identity.
;;; The logic is the following: if we want to orient the SDF along #(0 0
;;; 1), we don't have to do anything, so we are checking the standard
;;; identity.
;;; But once we know that we have to change the point, then we have to
;;; change it in inverse.

(declaim (inline foffset))
(defun foffset (f d)
  "Return the offset of distance D of F."
  (declare (real f d))
  (- f d))

(declaim (inline fshell-check))
(defun fshell-check (d)
  "Check if taking the shell of thickness D is a valid operation."
  (unless (plusp d)
    (error "Cannot take the shell of thickness ~A." d)))

(declaim (inline fshell))
(defun fshell (f d)
  "Return the shell of thickness D of F."
  (declare (real f d))
  (fshell-check d)
  (- (abs f) (/ d 2)))

(declaim (inline pmove-identity-p))
(defun pmove-identity-p (dx dy dz)
  "Return non-NIL if translating by (DX, DY, DZ) is the identity operation."
  (declare (real dx dy dz))
  (and (zerop dx) (zerop dy) (zerop dz)))

(declaim (inline pmove))
(defun pmove (x y z dx dy dz)
  "Translate (X, Y, Z) by (DX, DY, DZ)."
  (declare (real x y z dx dy dz))
  (cond ((pmove-identity-p dx dy dz) (values x y z))
        (t (values (+ x dx) (+ y dy) (+ z dz)))))

;;; Still useful for the version with vector d.
(declaim (inline pinvmove))
(defun pinvmove (x y z dx dy dz)
  "Inverse translate (X, Y, Z) by (DX, DY, DZ)."
  (declare (real x y z dx dy dz))
  (pmove x y z (- dx) (- dy) (- dz)))

(declaim (inline pscale1-identity-p))
(defun pscale1-identity-p (k)
  "Return non-NIL if scaling by scalar K is the identity operation."
  (declare (real k))
  (cond ((zerop k) (error "Cannot scale by 0."))
        (t (= k 1))))

(declaim (inline pscale1))
(defun pscale1 (x y z k)
  "Scale (X, Y, Z) by scalar K."
  (declare (real x y z k))
  (cond ((pscale1-identity-p k) (values x y z))
        (t (values (* x k) (* y k) (* z k)))))

;;; (PSCALE1 X Y Z (/ K)) is different.
(declaim (inline pinvscale1))
(defun pinvscale1 (x y z k)
  "Inverse scale (X, Y, Z) by scalar K."
  (declare (real x y z k))
  (cond ((pscale1-identity-p k) (values x y z))
        (t (values (/ x k) (/ y k) (/ z k)))))

(declaim (inline pscale3-identity-p))
(defun pscale3-identity-p (kx ky kz)
  "Return non-NIL if elementwise scaling by (KX, KY, KZ) is the identity operation."
  (declare (real kx ky kz))
  (cond ((or (zerop kx) (zerop ky) (zerop kz)) (error "Cannot scale by 0."))
        (t (and (= kx 1) (= ky 1) (= kz 1)))))

(declaim (inline pscale3))
(defun pscale3 (x y z kx ky kz)
  "Scale (X, Y, Z) elementwise by (KX, KY, KZ)."
  (declare (real x y z kx ky kz))
  (cond ((pscale3-identity-p kx ky kz) (values x y z))
        (t (values (* x kx) (* y ky) (* z kz)))))

(declaim (inline pinvscale3))
(defun pinvscale3 (x y z kx ky kz)
  "Inverse scale (X, Y, Z) elementwise by (KX, KY, KZ)."
  (declare (real x y z kx ky kz))
  (cond ((pscale3-identity-p kx ky kz) (values x y z))
        (t (values (/ x kx) (/ y ky) (/ z kz)))))

;;; There are two ways to deal with zero angles.
;;; The first is to check it inside the function, which is inline.
;;; When the function is inlined, it will be the equivalent to defining
;;; a compiler macro that checks if the angle is constant.
;;; When the function is not inlined, there is the additional
;;; conditional every time the function is called.
;;; If the conditional takes less time than the function would have
;;; taken, it is better to have all it in the inline function rather
;;; than in a compiler macro.
;;;
;;; In SBCL, with inlining, we get all the benefits of compiler macros
;;; with none of the inconveniences.

(declaim (inline protate-identity-p))
(defun protate-identity-p (u v w angle)
  "Return non-NIL if rotating about axis (U, V, W) by ANGLE is the identity operation."
  (declare (real u v w angle))
  (cond ((and (zerop u) (zerop v) (zerop w)) (error "Cannot rotate about the zero vector."))
        (t (zerop angle))))

;;; See section 3 of <http://scipp.ucsc.edu/~haber/ph216/rotation_12.pdf>
;;; or section 9.2 of <https://hdl.handle.net/2134/18050> for the
;;; derivation of the rotation matrix.
(declaim (inline protate))
(defun protate (x y z u v w angle)
  "Rotate (X, Y, Z) about axis (U, V, W) by ANGLE."
  (declare (real x y z u v w angle))
  (cond ((protate-identity-p u v w angle) (values x y z))
        (t (let ((c (cos angle))
                 (s (sin angle)))
             (cond ((and (zerop v) (zerop w))
                    (let ((s (* s (signum u))))
                      (values x
                              (+ (* y c) (* z (- s)))
                              (+ (* z c) (* y (+ s))))))
                   ((and (zerop u) (zerop w))
                    (let ((s (* s (signum v))))
                      (values (+ (* x c) (* z (+ s)))
                              y
                              (+ (* z c) (* x (- s))))))
                   ((and (zerop u) (zerop v))
                    (let ((s (* s (signum w))))
                      (values (+ (* x c) (* y (- s)))
                              (+ (* y c) (* x (+ s)))
                              z)))
                   (t
                    (let* ((axis-norm (hypot u v w))
                           (u (/ u axis-norm))
                           (v (/ v axis-norm))
                           (w (/ w axis-norm))
                           (1-c (- 1 c))
                           (uv-uvc (* u v 1-c))
                           (vw-vwc (* v w 1-c))
                           (wu-wuc (* w u 1-c))
                           (us (* u s))
                           (vs (* v s))
                           (ws (* w s)))
                      (values (+ (* x (+ c (* u u 1-c))) (* y (- uv-uvc ws)) (* z (+ wu-wuc vs)))
                              (+ (* y (+ c (* v v 1-c))) (* x (+ uv-uvc ws)) (* z (- vw-vwc us)))
                              (+ (* z (+ c (* w w 1-c))) (* x (- wu-wuc vs)) (* y (+ vw-vwc us)))))))))))

(declaim (inline pinvrotate))
(defun pinvrotate (x y z u v w angle)
  "Inverse rotate (X, Y, Z) about axis (U, V, W) by ANGLE."
  (declare (real x y z u v w angle))
  (protate x y z u v w (- angle)))

;;; There are an infinite number of rotation axes we can take in the xy
;;; plane to orient along the -z axis.
;;; Since we cannot choose a proper default, and because reflecting
;;; across the xy plane is inadvisable because the resulting object
;;; cannot be obtained by any rotation — except if the initial object is
;;; fully rotationally symmetric about the z axis — forbid the
;;; operation.
;;; Users can either reflect (when it will be possible), or choose an
;;; axis themselves and rotate.
;;; Eventually the orient operation could detect that it is orienting
;;; rotationally symmetric SDFs along the -z axis and allow it.
(declaim (inline porient-identity-p))
(defun porient-identity-p (u v w)
  "Return non-NIL if orienting along axis (U, V, W) is the identity operation."
  (declare (real u v w))
  (cond ((and (zerop u) (zerop v) (zerop w)) (error "Cannot orient along the zero vector."))
        ((and (zerop u) (zerop v) (minusp w)) (error "Cannot orient along -z axis."))
        (t (and (zerop u) (zerop v) (plusp w)))))

(declaim (inline porient))
(defun porient (x y z u v w)
  "Orient (X, Y, Z) along axis (U, V, W)."
  (declare (real x y z u v w))
  (cond ((porient-identity-p u v w) (values x y z))
        ((and (plusp u) (zerop v) (zerop w)) (values z y (- x)))
        ((and (minusp u) (zerop v) (zerop w)) (values (- z) y x))
        ((and (zerop u) (plusp v) (zerop w)) (values x z (- y)))
        ((and (zerop u) (minusp v) (zerop w)) (values x (- z) y))
        (t (let ((angle (angle-between/z u v w)))
             (multiple-value-bind (u v w) (cross/zp u v w)
               (protate x y z u v w angle))))))

(declaim (inline pinvorient))
(defun pinvorient (x y z u v w)
  "Inverse orient (X, Y, Z) along axis (U, V, W)."
  (declare (real x y z u v w))
  ;; PORIENT-IDENTITY-P checks the signs, so we cannot rely directly on
  ;; PORIENT here.
  ;; We could check for identity and then call PORIENT with the inverted
  ;; axis, but SBCL does not generate as efficient code.
  (cond ((porient-identity-p u v w) (values x y z))
        ((and (minusp u) (zerop v) (zerop w)) (values z y (- x)))
        ((and (plusp u) (zerop v) (zerop w)) (values (- z) y x))
        ((and (zerop u) (minusp v) (zerop w)) (values x z (- y)))
        ((and (zerop u) (plusp v) (zerop w)) (values x (- z) y))
        (t (let ((angle (angle-between/z u v w)))
             (multiple-value-bind (u v w) (cross/zp u v w)
               (pinvrotate x y z u v w angle))))))

;;; SBCL cannot optimize a nop setting the components of P back into
;;; itself, e.g., if the rotation angle is 0.
;;; So we need to check if the operation is mutating or not, and set the
;;; point's components only then.
;;;
;;; Users wishing to define optimized functions could directly implement
;;; the -INTO versions.
;;; Or, we could export this function, after choosing a better name.
;;; The only API users need to know is that the final return value is
;;; MUTATING-P.
(defmacro define-poperation-into (name operation operation-identity-p args)
  (check-type operation symbol)
  (check-type operation-identity-p symbol)
  (destructuring-bind (p . args) args
    (check-type p symbol)
    (multiple-value-bind (declarations unrolled-args)
        (loop for (kind arg) on args by #'cddr
              do (check-type kind (member :scalar :vector))
              if (eq kind :scalar)
                do (check-type arg symbol)
                and collect `(real ,arg) into declarations
                and collect arg into unrolled-args
              else
                do (check-type arg symbol)
                and collect `((vector * 3) ,arg) into declarations
                and nconc (list `(aref ,arg 0) `(aref ,arg 1) `(aref ,arg 2)) into unrolled-args
              finally (return (values declarations unrolled-args)))
      `(progn
         (declaim (inline ,name))
         (defun ,name (,p ,@(remove-if #'keywordp args))
           (declare ((vector * 3) ,p)
                    ,@declarations)
           (unless (,operation-identity-p ,@unrolled-args)
             (multiple-value-bind (x y z) (,operation (aref ,p 0) (aref ,p 1) (aref ,p 2) ,@unrolled-args)
               (setf (aref ,p 0) x (aref ,p 1) y (aref ,p 2) z)))
           ,p)))))

(defmacro define-poperation-identity-p-into (name operation-identity-p args)
  (check-type operation-identity-p symbol)
  (multiple-value-bind (declarations unrolled-args)
      (loop for (kind arg) on args by #'cddr
            do (check-type kind (member :scalar :vector))
            if (eq kind :scalar)
              do (check-type arg symbol)
              and collect `(real ,arg) into declarations
              and collect arg into unrolled-args
            else
              do (check-type arg symbol)
              and collect `((vector * 3) ,arg) into declarations
              and nconc (list `(aref ,arg 0) `(aref ,arg 1) `(aref ,arg 2)) into unrolled-args
            finally (return (values declarations unrolled-args)))
    `(progn
       (declaim (inline ,name))
       (defun ,name ,(remove-if #'keywordp args)
         (declare ,@declarations)
         (,operation-identity-p ,@unrolled-args)))))

(define-poperation-into pmove-into pmove pmove-identity-p (p :vector d))
(define-poperation-into pinvmove-into pinvmove pmove-identity-p (p :vector d))
(define-poperation-into pscale1-into pscale1 pscale1-identity-p (p :scalar k))
(define-poperation-into pinvscale1-into pinvscale1 pscale1-identity-p (p :scalar k))
(define-poperation-into pscale3-into pscale3 pscale3-identity-p (p :vector k))
(define-poperation-into pinvscale3-into pinvscale3 pscale3-identity-p (p :vector k))
(define-poperation-into protate-into protate protate-identity-p (p :vector v :scalar angle))
(define-poperation-into pinvrotate-into pinvrotate protate-identity-p (p :vector v :scalar angle))
(define-poperation-into porient-into porient porient-identity-p (p :vector v))
(define-poperation-into pinvorient-into pinvorient porient-identity-p (p :vector v))

(declaim (inline pscale-into))
(defun pscale-into (p k)
  (if (vectorp k) (pscale3-into p k) (pscale1-into p k)))

(declaim (inline pinvscale-into))
(defun pinvscale-into (p k)
  (if (vectorp k) (pinvscale3-into p k) (pinvscale1-into p k)))

(define-poperation-identity-p-into pmove-identity-p-into pmove-identity-p (:vector d))
(define-poperation-identity-p-into pscale1-identity-p-into pscale1-identity-p (:scalar k))
(define-poperation-identity-p-into pscale3-identity-p-into pscale3-identity-p (:vector k))
(define-poperation-identity-p-into protate-identity-p-into protate-identity-p (:vector v :scalar angle))
(define-poperation-identity-p-into porient-identity-p-into porient-identity-p (:vector v))

(declaim (inline pscale-identity-p-into))
(defun pscale-identity-p-into (k)
  (if (vectorp k) (pscale3-identity-p-into k) (pscale1-identity-p-into k)))

(defmacro with-local-sequence ((sequence) &body body)
  `(let ((,sequence (copy-seq ,sequence)))
     (declare (dynamic-extent ,sequence))
     ,@body))

;;; The SDF operation macros are a bit complicated for three reasons:
;;;
;;; - The DSL parser is extensible and for that reason simpler.
;;; - They support constant vars and also symbols.
;;; - They try to produce optimized code.

;;; There are no type declarations for when the arguments are symbols,
;;; because there is no way to detect the types automatically; the users
;;; have to specify them in the initial declarations, in which case they
;;; are useless here.
;;; I've left the type checks just to account for the symbol case, so
;;; that any errors are clearer.
;;;
;;; The underlying functions could also check the exact types, in case
;;; they are used elsewhere, e.g., in PROTATE, checking u, v, w are
;;; REAL.
;;; But that should be at least implicitly handled by the math
;;; operations for now.
;;;
;;; Some more optimizations that could be done would be expanding into
;;; the F if the operation is identity, but the way the underlying
;;; functions are implemented, SBCL should optimize them out.
;;; What SBCL cannot do is combine non-identity operations together.

;;; One issue with the :CHECK-ARGUMENTS protocol is that the operation
;;; has no way to report the actual offending forms.
;;; Perhaps the arguments should be provided as (:OPERATION ...) and
;;; (:VALUE ...) and the operations need to destructure them before
;;; proceeding.
;;; WITH-OPERATION-ARGUMENTS could transparently do the destructuring.
;;;
;;; Unfortunately, the stacktrace does not clearly reveal the location
;;; of the error because SDF-LAMBDA compiles the function.
;;;
;;; We could extend this macro to accept the whole form, for use in
;;; merging operations such as in MOVE and SCALE, so they don't have
;;; to explicitly evaluate constant arguments.
(defmacro with-operation-arguments (point args &body body)
  (check-type point symbol)
  `(cond ((eq ,point :check-arguments)
          ,@(loop for (arg kind) in args
                  do (check-type arg (or symbol cons))
                     (check-type kind (member :operation :value))
                  if (symbolp arg)
                    collect `(unless (eq ,arg ,kind)
                               (error "~:[Value~;Operation~] provided for ~
                                       ~:[operation~;value~] ~S."
                                      (eq ,arg :operation)
                                      (eq ,kind :value)
                                      ',arg))
                  else
                    collect (destructuring-bind (rest-keyword rest-arg) arg
                              (assert (eq '&rest rest-keyword))
                              (let ((arg-var (gensym (string rest-arg))))
                                `(loop for ,arg-var in ,rest-arg
                                       do (unless (eq ,arg-var ,kind)
                                            (error "~:[Value~;Operation~] found among ~
                                                    ~:[operations~;values~] ~S."
                                                   (eq ,arg-var :operation)
                                                   (eq ,kind :value)
                                                   ',rest-arg)))))))
         (t
          (let (,@(loop for (arg kind) in args
                        do (check-type arg (or symbol cons))
                           (check-type kind (member :operation :value))
                        when (and (symbolp arg) (eq kind :value))
                          ;; Evaluating constant &rest argument is currently unsupported,
                          ;; if even possible.
                          collect `(,arg (if (constantp ,arg) (eval ,arg) ,arg))))
            ,@body))))

(defun eval/mutating-p (operation)
  (destructuring-bind (name point . args) operation
    (declare (ignore name args))
    (and (eq point :copy-point-p) (eval operation))))

(defmacro complement (p f)
  (with-operation-arguments p ((f :operation))
    (case p
      (:copy-point-p (eval/mutating-p f))
      (t `(- ,f)))))

(defmacro union (p f1 &rest fs)
  (with-operation-arguments p ((f1 :operation)
                               ((&rest fs) :operation))
    (case p
      (:copy-point-p nil)
      (t `(min ,f1 ,@fs)))))

(defmacro intersection (p f1 &rest fs)
  (with-operation-arguments p ((f1 :operation)
                               ((&rest fs) :operation))
    (case p
      (:copy-point-p nil)
      (t `(max ,f1 ,@fs)))))

(defmacro difference (p f1 &rest fs)
  (with-operation-arguments p ((f1 :operation)
                               ((&rest fs) :operation))
    (case p
      ;; might be better to call intersection and complement with :copy-point-p
      (:copy-point-p nil)
      (t `(intersection ,p ,f1 ,@(loop for f in fs collect `(complement ,p ,f)))))))

(defmacro offset (p f d)        ; morphological dilation
  (with-operation-arguments p ((f :operation)
                               (d :value))
    (case p
      (:copy-point-p (eval/mutating-p f))
      (t `(foffset ,f ,d)))))

(defmacro shell (p f d)
  (with-operation-arguments p ((f :operation)
                               (d :value))
    (case p
      (:copy-point-p (eval/mutating-p f))
      (t `(fshell ,f ,d)))))

(defmacro move (p f d)
  (with-operation-arguments p ((f :operation)
                               (d :value))
    (when (and (constantp d) (eq 'move (first f)))
      (destructuring-bind (op p f d2) f
        (declare (ignore op))
        (when (constantp d2)
          (let ((d (map 'vector #'+ d (eval d2))))
            (return-from move `(move ,p ,f ,d))))))
    (case p
      (:copy-point-p
       (or (not (and (constantp d) (pmove-identity-p-into d)))
           (eval/mutating-p f)))
      (t `(progn (pinvmove-into ,p ,d) ,f)))))

(defmacro scale (p f k)
  (with-operation-arguments p ((f :operation)
                               (k :value))
    (when (and (constantp k) (eq 'scale (first f)))
      (destructuring-bind (op p f k2) f
        (declare (ignore op))
        (when (constantp k2)
          (let ((k (map 'vector #'*
                        (if (vectorp k) k (make-array 3 :initial-element k))
                        (let ((k2 (eval k2)))
                          (if (vectorp k2) k2 (make-array 3 :initial-element k2))))))
            `(return-from scale (scale ,p ,f ,k))))))
    (case p
      (:copy-point-p
       (or (not (and (constantp k) (pscale-identity-p-into k)))
           (eval/mutating-p f)))
      (t
       `(* (progn (pinvscale-into ,p ,k) ,f)
           ;; bauble.studio/help mentions that scale distorts the space by
           ;; the smallest component of the vector.
           ;; I guess that is what is happening here.
           ;; I first saw this product in fogleman/sdf.
           ;; https://iquilezles.org/articles/distfunctions/ just shows
           ;; isotropic scaling, where it multiplies by the factor.
           (if (vectorp ,k)
               (min (aref ,k 0) (aref ,k 1) (aref ,k 2))
               ,k))))))

;;; Could chain rotations by computing the final rotation matrix.
(defmacro rotate (p f v angle)  ; angle in radians
  (with-operation-arguments p ((f :operation)
                               (v :value)
                               (angle :value))
    (case p
      (:copy-point-p
       ;; If V is not constant, we can still assert that the operation
       ;; is identity.
       ;; PINVROTATE-INTO calls PROTATE-IDENTITY-P-INTO again anyway,
       ;; which will catch the situation where the axis is the zero
       ;; vector.
       (or (not (and (constantp angle) (protate-identity-p-into
                                        (if (constantp v) v #(0 0 1))
                                        angle)))
           (eval/mutating-p f)))
      (t
       ;; SBCL seems to detect the proper type for the angle to ensure the
       ;; the transcendental functions return the proper types (and not
       ;; just single-float) when the angle is constant.
       ;; Otherwise, to coerce the angle, would require Trucler to query
       ;; the element type of P.
       `(progn (pinvrotate-into ,p ,v ,angle) ,f)))))

;;; Multiple orients would have to be converted into rotations.
;;; Though multiple orients along certain axes could be combined.
;;;
;;; If the toplevel form, i.e., COMPILING, gets a way to declare the
;;; types, we could check the types at compiletime with Trucler instead
;;; of with LOCALLY.
(defmacro orient (p f v)
  (with-operation-arguments p ((f :operation)
                               (v :value))
    (case p
      (:copy-point-p
       (or (not (and (constantp v) (porient-identity-p-into v)))
           (eval/mutating-p f)))
      (t `(progn (pinvorient-into ,p ,v) ,f)))))

;;;** Bound operations

;;; Infinity signs should be compared only with PLUSP and MINUSP, or via
;;; INFINITY-SIGN.
;;; The best would be via MINUSP, because nothing currently prevents
;;; users from passing a sign of 0, for which SIGNUM returns 0.
;;; This way, 0 implicitly means positive infinity.
;;;
;;; Another way this could be done, which would absolutely ensure the
;;; sign is correct, is to defclass infinity and subclasses +infinity
;;; and -infinity, which would specialize the accessor.
;;; That would be more useful if we needed to specialize to positive or
;;; negative infinity, which I don't need at the moment.
(defstruct (infinity (:constructor %make-infinity (sign))
                     (:predicate infinityp))
  (sign 1 :type (or (eql -1) (eql 1)) :read-only t))

(defun infinity (sign)
  (when (zerop sign)
    (error "Infinity cannot have zero sign."))
  (%make-infinity (signum sign)))

;;; (DEFCONSTANT +INF (INFINITY)) would be nice, but requires
;;; ALEXANDRIA:DEFINE-CONSTANT.

(defun +inf ()
  (%make-infinity 1))

(defun -inf ()
  (%make-infinity -1))

(defmethod print-object ((number infinity) stream)
  (format stream "#.(~S)" (if (minusp (infinity-sign number)) '-inf '+inf))
  number)

(defun +infinityp (x)
  (if (not (infinityp x)) nil (plusp (infinity-sign x))))

(defun -infinityp (x)
  (if (not (infinityp x)) nil (minusp (infinity-sign x))))

(defgeneric extended-negate (a))
(defgeneric extended+ (a b))
(defgeneric extended* (a b))
(defgeneric extended< (a b))
(defgeneric extended> (a b))
(defgeneric extended-min (a b))
(defgeneric extended-max (a b))

(defmethod extended-negate ((a real))
  (- a))

(defmethod extended-negate ((a infinity))
  (infinity (- (infinity-sign a))))

(defmethod extended+ ((a real) (b real))
  (+ a b))

(defmethod extended+ ((a real) (b infinity))
  b)

(defmethod extended+ ((a infinity) (b real))
  a)

(defmethod extended+ ((a infinity) (b infinity))
  (cond ((eql (infinity-sign a) (infinity-sign b)) a)
        (t (error "Cannot add ~S and ~S." a b))))

(defmethod extended* ((a real) (b real))
  (* a b))

(defmethod extended* ((a real) (b infinity))
  (when (zerop a)
    (error "Cannot multiply zero and infinity."))
  (infinity (* (signum a) (infinity-sign b))))

(defmethod extended* ((a infinity) (b real))
  (when (zerop b)
    (error "Cannot multiply zero and infinity."))
  (infinity (* (infinity-sign a) (signum b))))

(defmethod extended* ((a infinity) (b infinity))
  (infinity (* (infinity-sign a) (infinity-sign b))))

(defmethod extended< ((a real) (b real))
  (< a b))

(defmethod extended< ((a real) (b infinity))
  (+infinityp b))

(defmethod extended< ((a infinity) (b real))
  (-infinityp a))

(defmethod extended< ((a infinity) (b infinity))
  (and (-infinityp a) (+infinityp b)))

(defmethod extended> ((a real) (b real))
  (> a b))

(defmethod extended> ((a real) (b infinity))
  (-infinityp b))

(defmethod extended> ((a infinity) (b real))
  (+infinityp a))

(defmethod extended> ((a infinity) (b infinity))
  (and (+infinityp a) (-infinityp b)))

(defmethod extended-min (a b)
  (if (extended< a b) a b))

(defmethod extended-max (a b)
  (if (extended> a b) a b))

;;; These operations on bounds exist only to facilitate boolean
;;; operations on bounds.
;;; They are only distantly related to the analogous arithmetic
;;; operations.
;;; For this reason, we cannot add or multiply two bounds, etc.

(defgeneric bound+ (a b))
(defgeneric bound* (a b))
(defgeneric bound-min (a b))
(defgeneric bound-max (a b))

(defmethod bound+ (a b)
  (error "Cannot add ~S and ~S." a b))

(defmethod bound* (a b)
  (error "Cannot multiply ~S and ~S." a b))

;;; We can obtain a complemented bound only by complementing a bound.
;;;
;;; A bound always has infinity as one of its components, and may have
;;; two.
;;; When there are two, they are the same infinity.
;;; Since LBOUND complement has to be negative infinity, and if infinity
;;; value, both have to be identical, VALUE could be &optional and have
;;; a default value of positive or negative infinity.
;;; It would make the printed representation shorter.
;;; But for now I will leave VALUE as required.
;;;
;;; Lower bounds have to be -inf, and +inf for upper?
;;; Does it make sense to have +inf for a lower bound?
(defstruct (bound (:constructor %make-bound (value complement))
                  (:predicate boundp))
  (value 0 :type (or real infinity) :read-only t)
  (complement 0 :type (or real infinity) :read-only t))

(defun lbound (value)
  (declare ((or real infinity) value))
  (unless (or (not (infinityp value)) (-infinityp value))
    (error "~S cannot be a lower bound." value))
  (%make-bound value (-inf)))

(defun lboundp (bound)
  (declare (bound bound))
  (or (-infinityp (bound-complement bound))
      (-infinityp (bound-value bound))))

(defun ubound (value)
  (declare ((or real infinity) value))
  (unless (or (not (infinityp value)) (+infinityp value))
    (error "~S cannot be an upper bound." value))
  (%make-bound value (+inf)))

(defun uboundp (bound)
  (declare (bound bound))
  (or (+infinityp (bound-complement bound))
      (+infinityp (bound-value bound))))

(defun complement-bound (bound)
  (declare (bound bound))
  (%make-bound (bound-complement bound) (bound-value bound)))

(defmethod print-object ((bound bound) stream)
  (let ((value (bound-value bound))
        (complement (bound-complement bound))
        (kind (if (lboundp bound) 'lbound 'ubound)))
    (cond ((infinityp complement)
           (format stream "#.(~S ~S)" kind value))
          (t
           (format stream "#.(~S #.(~S ~S))" 'complement-bound kind complement))))
  bound)

(defun infinity-bound-p (bound)
  (and (infinityp (bound-value bound))
       (infinityp (bound-complement bound))))

(defmethod bound+ ((a real) (b bound))
  (%make-bound (extended+ a (bound-value b))
               (extended+ a (bound-complement b))))

(defmethod bound+ ((a bound) (b real))
  (%make-bound (extended+ b (bound-value a))
               (extended+ b (bound-complement a))))

(defmethod bound* ((a real) (b bound))
  (%make-bound (extended* a (bound-value b))
               (extended* a (bound-complement b))))

(defmethod bound* ((a bound) (b real))
  (%make-bound (extended* b (bound-value a))
               (extended* b (bound-complement a))))

(defmethod bound-min ((a bound) (b bound))
  ;; Min/max because of De Morgan's laws.
  (%make-bound (extended-min (bound-value a) (bound-value b))
               (extended-max (bound-complement a) (bound-complement b))))

(defmethod bound-max ((a bound) (b bound))
  ;; Max/min because of De Morgan's laws.
  (%make-bound (extended-max (bound-value a) (bound-value b))
               (extended-min (bound-complement a) (bound-complement b))))

(defstruct (bounds (:constructor %make-bounds (lx ly lz ux uy uz))
                   (:predicate boundsp))
  (lx (lbound (-inf)) :type bound :read-only t)
  (ly (lbound (-inf)) :type bound :read-only t)
  (lz (lbound (-inf)) :type bound :read-only t)
  (ux (lbound (+inf)) :type bound :read-only t)
  (uy (lbound (+inf)) :type bound :read-only t)
  (uz (lbound (+inf)) :type bound :read-only t))

;;; Complementing bounds is not the same as complementing infinity.
;;; LOWER's real complement starts at -Inf because it has to invert that way.
;;;
;;; Ok, remember, complement just takes the negative of the function.
;;; Not the opposite bounds.
;;; So complement of gyroid bounding box is still infinity.
;;; But that's because the initial bounding box is infinity.
;;;
;;; But now, if bounding box is empty...
;;; Basically, can we have a Inf .. -Inf bounding box?
;;; I don't think so...
;;;
;;; TODO: Basically take all the shapes I know and what is complement of them?
;;; Think of half-planes too, etc.
;;;
;;; TODO: Forbid +inf for lower bound, etc.?
;;;
;;; There are two ways to deal with COMPLEMENT*.
;;; If the lower and upper complements are -inf and +inf, regardless of the actual bounds,
;;; in which case when complementing, we just complement in place;
;;; or the lower and upper complements are +inf and -inf, in which case we have to swap
;;; the lower and upper bounds and also complement them.
;;;
;;; For basic cases, it's about the same, but when complementing a
;;; half-infinite volume, e.g., the whole +x volume in 2D or 3D, it
;;; changes a bit.
;;; For complement, it's not a really big deal, I guess it will depend
;;; on the other operations, union, intersection, etc.
;;;
;;; XXX empty cases with infinities I'm not sure.
;;; In that, is it for sure that lower bounds must always be -inf, upper
;;; +inf??
;;; I can have empty bounds when lower is greater than upper, but do the
;;; infs have to remain static?
(defun bounds (lx ly lz ux uy uz)
  (flet ((lower (x)
           (cond ((not (boundp x)) (lbound x))
                 ((lboundp x) x)
                 (t (error "~S is not a lower bound." x))))
         (upper (x)
           (cond ((not (boundp x)) (ubound x))
                 ((uboundp x) x)
                 (t (error "~S is not an upper bound." x)))))
    (%make-bounds (lower lx) (lower ly) (lower lz)
                  (upper ux) (upper uy) (upper uz))))

(defun format-bound (stream object &rest args)
  (declare (ignore args))
  (flet ((format-component (stream object)
           (cond ((+infinityp object) (write-string "+inf" stream))
                 ((-infinityp object) (write-string "-inf" stream))
                 (t (prin1 object stream)))))
    (cond (*print-readably* (prin1 object stream))
          (t (let ((value (bound-value object))
                   (complement (bound-complement object)))
               ;; Either the value or the complement is infinity, so if
               ;; the complement is finite, it is what we are interested
               ;; in printing.
               ;; The parenthesized complement output matches how
               ;; complemented bounds omit the infinity when printing.
               (cond ((infinityp complement)
                      (format-component stream value))
                     (t
                      (write-string "(" stream)
                      (format-component stream complement)
                      (write-string ")" stream))))))))

(defmethod print-object ((bounds bounds) stream)
  (format stream "~A~S " (if *print-readably* "#.(" "#<") 'bounds)
  (format-bound stream (bounds-lx bounds))
  (write-char #\  stream)
  (format-bound stream (bounds-ly bounds))
  (write-char #\  stream)
  (format-bound stream (bounds-lz bounds))
  (write-char #\  stream)
  (format-bound stream (bounds-ux bounds))
  (write-char #\  stream)
  (format-bound stream (bounds-uy bounds))
  (write-char #\  stream)
  (format-bound stream (bounds-uz bounds))
  (write-string (if *print-readably* ")" ">") stream)
  bounds)

;;; Simple cases:
;;;
;;;   (complement* (bounds -1 -1 -1 1 1 1))
;;;   ;; => #<BOUNDS (-1) (-1) (-1) (1) (1) (1)>
;;;   (complement* (complement* (bounds -1 -1 -1 1 1 1)))
;;;   ;; => #<BOUNDS -1 -1 -1 1 1 1>
;;;   (complement* (bounds -1 -1 (-inf) 1 1 (+inf)))
;;;   ;; => #<BOUNDS (-1) (-1) -inf (1) (1) +inf>
;;;
;;; Although for a given equation we can have an object occupying a
;;; half-space (4 quadrants unbounded), e.g., the +z half-space, we
;;; cannot assume that its complement will occupy only the -z
;;; half-space, because the object could be a half-space TPMS, which
;;; when complemented actually occupies the whole space.
;;; As for quarter-spaces (2 quadrants unbounded) and eighth-spaces (1
;;; quadrant unbounded), complementing them would always occupy the
;;; whole space.
;;;
;;; Half, quarter and eighth spaces:
;;;
;;;   (complement* (bounds (-inf) (-inf) 0 (+inf) (+inf) (+inf)))
;;;   ;; => #<BOUNDS -inf -inf (0) +inf +inf +inf>
;;;   (complement* (bounds (-inf) 0 0 (+inf) (+inf) (+inf)))
;;;   ;; => #<BOUNDS -inf (0) (0) +inf +inf +inf>
;;;   (complement* (bounds 0 0 0 (+inf) (+inf) (+inf)))
;;;   ;; => #<BOUNDS (0) (0) (0) +inf +inf +inf>
(defun complement* (a)
  (declare (bounds a))
  (bounds (complement-bound (bounds-lx a))
          (complement-bound (bounds-ly a))
          (complement-bound (bounds-lz a))
          (complement-bound (bounds-ux a))
          (complement-bound (bounds-uy a))
          (complement-bound (bounds-uz a))))

;;; Basic cases:
;;;
;;;   (union* (bounds -1 -1 -1 1 1 1) (bounds 0 0 0 2 2 2))
;;;   ;; => #<BOUNDS -1 -1 -1 2 2 2>
;;;   (union* (bounds -2 -2 -2 -1 -1 -1) (bounds 1 1 1 2 2 2))
;;;   ;; => #<BOUNDS -2 -2 -2 2 2 2>
;;;   (union* (bounds -1 -1 (-inf) 1 1 1) (bounds 0 0 0 2 2 (+inf)))
;;;   ;; => #<BOUNDS -1 -1 -inf 2 2 +inf>
;;;
;;; De Morgan's law for complemented intersection:
;;;
;;;   (union* (complement* (bounds -1 -1 -1 1 1 1)) (complement* (bounds 0 0 0 2 2 2)))
;;;   ;; => #<BOUNDS (0) (0) (0) (1) (1) (1)>
;;;   (union* (complement* (bounds -2 -2 -2 -1 -1 -1)) (complement* (bounds 1 1 1 2 2 2)))
;;;   ;; => #<BOUNDS (1) (1) (1) (-1) (-1) (-1)>
;;;   (union* (complement* (bounds -1 -1 -1 1 1 1)) (bounds 0 0 0 2 2 2))
;;;   ;; => #<BOUNDS (-1) (-1) (-1) (1) (1) (1)>
;;;   (union* (complement* (bounds -1 -1 (-inf) 1 1 1)) (complement* (bounds 0 0 0 2 2 (+inf))))
;;;   ;; => #<BOUNDS (0) (0) (0) (1) (1) (1)>
(defun union* (a b)
  (declare (bounds a b))
  (bounds (bound-min (bounds-lx a) (bounds-lx b))
          (bound-min (bounds-ly a) (bounds-ly b))
          (bound-min (bounds-lz a) (bounds-lz b))
          (bound-max (bounds-ux a) (bounds-ux b))
          (bound-max (bounds-uy a) (bounds-uy b))
          (bound-max (bounds-uz a) (bounds-uz b))))

;;; Basic cases:
;;;
;;;   (intersection* (bounds -1 -1 -1 1 1 1) (bounds 0 0 0 2 2 2))
;;;   ;; => #<BOUNDS 0 0 0 1 1 1>
;;;   (intersection* (bounds -2 -2 -2 -1 -1 -1) (bounds 1 1 1 2 2 2))
;;;   ;; => #<BOUNDS 1 1 1 -1 -1 -1>
;;;   (complement* (intersection* (bounds -2 -2 -2 -1 -1 -1) (bounds 1 1 1 2 2 2)))
;;;   ;; => #<BOUNDS (1) (1) (1) (-1) (-1) (-1)>
;;;   (intersection* (bounds -1 -1 (-inf) 1 1 1) (bounds 0 0 0 2 2 (+inf)))
;;;   ;; => #<BOUNDS 0 0 0 1 1 1>
;;;
;;; De Morgan's law for complemented union:
;;;
;;;   (intersection* (complement* (bounds -1 -1 -1 1 1 1)) (complement* (bounds 0 0 0 2 2 2)))
;;;   ;; => #<BOUNDS (-1) (-1) (-1) (2) (2) (2)>
;;;   (intersection* (complement* (bounds -1 -1 -1 1 1 1)) (bounds 0 0 0 2 2 2))
;;;   ;; => #<BOUNDS 0 0 0 2 2 2>
;;;   (intersection* (complement* (bounds -1 -1 (-inf) 1 1 1)) (complement* (bounds 0 0 0 2 2 (+inf))))
;;;   ;; => #<BOUNDS (-1) (-1) -inf (2) (2) +inf>
(defun intersection* (a b)
  (declare (bounds a b))
  (bounds (bound-max (bounds-lx a) (bounds-lx b))
          (bound-max (bounds-ly a) (bounds-ly b))
          (bound-max (bounds-lz a) (bounds-lz b))
          (bound-min (bounds-ux a) (bounds-ux b))
          (bound-min (bounds-uy a) (bounds-uy b))
          (bound-min (bounds-uz a) (bounds-uz b))))

(defun difference* (a b)
  (declare (bounds a b))
  (intersection* a (complement* b)))

;;; Cases:
;;;
;;;   (offset* (bounds -1 -1 -1 1 1 1) 1)
;;;   ;; => #<BOUNDS -2 -2 -2 2 2 2>
;;;   (offset* (bounds -1 -1 (-inf) 1 1 (+inf)) 1)
;;;   ;; => #<BOUNDS -2 -2 -inf 2 2 +inf>
(defun offset* (a d)
  (declare (bounds a)
           (real d))
  (bounds (bound+ (bounds-lx a) (- d))
          (bound+ (bounds-ly a) (- d))
          (bound+ (bounds-lz a) (- d))
          (bound+ (bounds-ux a) d)
          (bound+ (bounds-uy a) d)
          (bound+ (bounds-uz a) d)))

;;; Cases:
;;;
;;;   (shell* (bounds -1 -1 -1 1 1 1) 0)
;;;   ;; => error
;;;   (shell* (bounds -1 -1 -1 1 1 1) -1)
;;;   ;; => error
;;;   (shell* (bounds -1 -1 -1 1 1 1) 2)
;;;   ;; => #<BOUNDS -2 -2 -2 2 2 2>
;;;   (shell* (bounds -1 -1 (-inf) 1 1 (+inf)) 2)
;;;   ;; => #<BOUNDS -2 -2 -inf 2 2 +inf>
(defun shell* (a d)
  (declare (bounds a)
           (real d))
  (fshell-check d)
  (let ((d/2 (/ d 2)))
    (bounds (bound+ (bounds-lx a) (- d/2))
            (bound+ (bounds-ly a) (- d/2))
            (bound+ (bounds-lz a) (- d/2))
            (bound+ (bounds-ux a) d/2)
            (bound+ (bounds-uy a) d/2)
            (bound+ (bounds-uz a) d/2))))

;;; Cases:
;;;
;;;   (move* (bounds -1 -1 -1 1 1 1) #(0 0 0))
;;;   ;; => #<BOUNDS -1 -1 -1 1 1 1>
;;;   (move* (bounds -1 -1 -1 1 1 1) #(1 1 1))
;;;   ;; => #<BOUNDS 0 0 0 2 2 2>
;;;   (move* (bounds -1 -1 (-inf) 1 1 (+inf)) #(1 1 1))
;;;   ;; => #<BOUNDS 0 0 -inf 2 2 +inf>
(defun move* (a d)
  (declare (bounds a)
           ((vector * 3) d))
  (when (pmove-identity-p-into d)
    (return-from move* a))
  (bounds (bound+ (bounds-lx a) (aref d 0))
          (bound+ (bounds-ly a) (aref d 1))
          (bound+ (bounds-lz a) (aref d 2))
          (bound+ (bounds-ux a) (aref d 0))
          (bound+ (bounds-uy a) (aref d 1))
          (bound+ (bounds-uz a) (aref d 2))))

;;; Positive cases:
;;;
;;;   (scale* (bounds -1 -1 -1 1 1 1) 1)
;;;   ;; => #<BOUNDS -1 -1 -1 1 1 1>
;;;   (scale* (bounds -1 -1 -1 1 1 1) 0)
;;;   ;; => error
;;;   (scale* (bounds -1 -1 -1 1 1 1) 2)
;;;   ;; => #<BOUNDS -2 -2 -2 2 2 2>
;;;   (scale* (bounds -1 -1 -1 1 1 1) #(1 2 3))
;;;   ;; => #<BOUNDS -1 -2 -3 1 2 3>
;;;   (scale* (bounds -1 -1 (-inf) 1 1 (+inf)) 2)
;;;   ;; => #<BOUNDS -2 -2 -inf 2 2 +inf>
;;;   (scale* (bounds -1 -1 (-inf) 1 1 (+inf)) #(1 2 3))
;;;   ;; => #<BOUNDS -1 -2 -inf 1 2 +inf>
;;;
;;; Negative cases:
;;;
;;;   (scale* (bounds -1 -1 -1 1 1 1) -2)
;;;   ;; => #<BOUNDS -2 -2 -2 2 2 2>
;;;   (scale* (bounds -1 -1 (-inf) 1 1 (+inf)) -2)
;;;   ;; => #<BOUNDS -2 -2 -inf 2 2 +inf>
(defun scale* (a k)
  (declare (bounds a)
           ((or real (vector * 3)) k))
  (when (pscale-identity-p-into k)
    (return-from scale* a))
  (let ((lx (bounds-lx a))
        (ly (bounds-ly a))
        (lz (bounds-lz a))
        (ux (bounds-ux a))
        (uy (bounds-uy a))
        (uz (bounds-uz a))
        (kx (if (vectorp k) (aref k 0) k))
        (ky (if (vectorp k) (aref k 1) k))
        (kz (if (vectorp k) (aref k 2) k)))
    (bounds (bound* kx (if (minusp kx) ux lx))
            (bound* ky (if (minusp ky) uy ly))
            (bound* kz (if (minusp kz) uz lz))
            (bound* kx (if (minusp kx) lx ux))
            (bound* ky (if (minusp ky) ly uy))
            (bound* kz (if (minusp kz) lz uz)))))

;;; Cases:
;;;
;;;   (rotate* (bounds 0 0 0 1 1 1) #(0 0 1) 0)
;;;   ;; => #<BOUNDS 0 0 0 1 1 1>
;;;   (rotate* (bounds 0 0 0 1 1 1) #(0 0 0) 0)
;;;   ;; => error
;;;   (rotate* (bounds 0 0 0 1 1 1) #(0 0 1) (* 2 pi))
;;;   ;; => #<BOUNDS 0.0d0 -2.4492935982947064d-16 0 1.0000000000000002d0 1.0d0 1>
;;;   (rotate* (bounds 0 0 0 1 1 1) #(0 0 1) pi)
;;;   ;; => #<BOUNDS -1.0000000000000002d0 -1.0d0 0 -0.0d0 1.2246467991473532d-16 1>
;;;   (rotate* (bounds 0 0 0 1 1 1) #(0 0 1) (/ pi 4))
;;;   ;; => #<BOUNDS -0.7071067811865475d0 0.0d0 0 0.7071067811865476d0 1.414213562373095d0 1>
;;;   (rotate* (complement* (bounds 0 0 0 1 1 1)) #(0 0 1) (/ pi 4))
;;;   ;; => #<BOUNDS (-0.7071067811865475d0) (0.0d0) (0) (0.7071067811865476d0) (1.414213562373095d0) (1)>
(defun rotate* (a v angle)
  (declare (bounds a)
           ((vector * 3) v)
           (real angle))
  (when (protate-identity-p-into v angle)
    (return-from rotate* a))
  ;; Checking if the angle is a multiple of pi/2 is risky, and anyway
  ;; the result will most likely be boxed at the end.
  ;; But we are already checking for 0, maybe a threshold a few times
  ;; the appropriate FLOAT-EPSILON would be sufficient.
  ;;
  ;; If we do that, then we could also store the rotation of an infinity
  ;; or complemented bounding box, and if the final rotation (after
  ;; several rotations) ends up being a multiple of pi/2 we could
  ;; compute it.
  (flet ((bound-real (bound)
           (let ((value (bound-value bound)))
             (if (infinityp value) (bound-complement bound) value)))
         ;; XXX Does complementing the result if only one of the initial bounds
         ;; is infinity make sense?
         ;; I don't think I have tested that case.
         (min* (l0 u0 number &rest numbers)
           (let ((bound (lbound (reduce #'min numbers :initial-value number))))
             (if (or (infinityp (bound-value l0))
                     (infinityp (bound-value u0)))
                 (complement-bound bound) bound)))
         (max* (l0 u0 number &rest numbers)
           (let ((bound (ubound (reduce #'max numbers :initial-value number))))
             (if (or (infinityp (bound-value l0))
                     (infinityp (bound-value u0)))
                 (complement-bound bound) bound))))
    (let ((lx (bounds-lx a))
          (ly (bounds-ly a))
          (lz (bounds-lz a))
          (ux (bounds-ux a))
          (uy (bounds-uy a))
          (uz (bounds-uz a))
          (vx (aref v 0))
          (vy (aref v 1))
          (vz (aref v 2)))
      (cond
        ((not (or (infinity-bound-p lx) (infinity-bound-p ly) (infinity-bound-p lz)
                  (infinity-bound-p ux) (infinity-bound-p uy) (infinity-bound-p uz)))
         (flet ((min/x (a &rest bs) (apply #'min* lx ux a bs))
                (min/y (a &rest bs) (apply #'min* ly uy a bs))
                (min/z (a &rest bs) (apply #'min* lz uz a bs))
                (max/x (a &rest bs) (apply #'max* lx ux a bs))
                (max/y (a &rest bs) (apply #'max* ly uy a bs))
                (max/z (a &rest bs) (apply #'max* lz uz a bs)))
           (let* ((l (vector (bound-real lx) (bound-real ly) (bound-real lz)))
                  (u (vector (bound-real ux) (bound-real uy) (bound-real uz)))
                  (p0 l)
                  (p1 (vector (aref u 0) (aref l 1) (aref l 2)))
                  (p2 (vector (aref l 0) (aref u 1) (aref l 2)))
                  (p3 (vector (aref u 0) (aref u 1) (aref l 2)))
                  (p4 (vector (aref l 0) (aref l 1) (aref u 2)))
                  (p5 (vector (aref u 0) (aref l 1) (aref u 2)))
                  (p6 (vector (aref l 0) (aref u 1) (aref u 2)))
                  (p7 u))
             ;; Could optimize with X-AXIS-P, etc., but the bounding box
             ;; is evaluated much less often than the SDF, so it's not worth it.
             (protate-into p0 v angle)
             (protate-into p1 v angle)
             (protate-into p2 v angle)
             (protate-into p3 v angle)
             (protate-into p4 v angle)
             (protate-into p5 v angle)
             (protate-into p6 v angle)
             (protate-into p7 v angle)
             (bounds (min/x (aref p0 0) (aref p1 0) (aref p2 0) (aref p3 0)
                            (aref p4 0) (aref p5 0) (aref p6 0) (aref p7 0))
                     (min/y (aref p0 1) (aref p1 1) (aref p2 1) (aref p3 1)
                            (aref p4 1) (aref p5 1) (aref p6 1) (aref p7 1))
                     (min/z (aref p0 2) (aref p1 2) (aref p2 2) (aref p3 2)
                            (aref p4 2) (aref p5 2) (aref p6 2) (aref p7 2))
                     (max/x (aref p0 0) (aref p1 0) (aref p2 0) (aref p3 0)
                            (aref p4 0) (aref p5 0) (aref p6 0) (aref p7 0))
                     (max/y (aref p0 1) (aref p1 1) (aref p2 1) (aref p3 1)
                            (aref p4 1) (aref p5 1) (aref p6 1) (aref p7 1))
                     (max/z (aref p0 2) (aref p1 2) (aref p2 2) (aref p3 2)
                            (aref p4 2) (aref p5 2) (aref p6 2) (aref p7 2))))))
        ;; x-axis
        ((and (zerop vy) (zerop vz)) (bounds lx (-inf) (-inf) ux (+inf) (+inf)))
        ;; y-axis
        ((and (zerop vx) (zerop vz)) (bounds (-inf) ly (-inf) (+inf) uy (+inf)))
        ;; z-axis
        ((and (zerop vx) (zerop vy)) (bounds (-inf) (-inf) lz (+inf) (+inf) uz))
        (t (bounds (-inf) (-inf) (-inf) (+inf) (+inf) (+inf)))))))

;;; Cases:
;;;
;;;   (orient* (bounds 0 0 0 2 2 2) #(0 0 1))
;;;   ;; => #<BOUNDS 0 0 0 2 2 2>
;;;   (orient* (bounds 0 0 0 2 2 2) #(0 0 -1))
;;;   ;; => error
;;;   (orient* (bounds 0 0 0 2 2 2) #(0 0 0))
;;;   ;; => error
;;;   (orient* (bounds 0 0 0 1 1 1) #(1 0 1))
;;;   ;; => #<BOUNDS 0.0 0 -0.70710677 1.4142135 1 0.70710677>
;;;   (orient* (bounds 0 0 0 1 1 1) #(0 1 1))
;;;   ;; => #<BOUNDS 0 0.0 -0.70710677 1 1.4142135 0.70710677>
;;;
;;;   ;; x axis
;;;   (orient* (bounds 0 0 0 2 2 2) #(1 0 0))
;;;   ;; => #<BOUNDS 0 0 -2 2 2 0>
;;;   (orient* (bounds 0 0 0 2 2 2) #(-1 0 0))
;;;   ;; => #<BOUNDS -2 0 0 0 2 2>
;;;   (rotate* (bounds 0 0 0 2 2 2) #(0 1 0) (/ pi 2))
;;;   ;; => #<BOUNDS 0.0d0 0 -2.0d0 2.0d0 2 1.2246467991473532d-16>
;;;   (rotate* (bounds 0 0 0 2 2 2) #(0 -1 0) (/ pi 2))
;;;   ;; => #<BOUNDS -2.0d0 0 0.0d0 1.2246467991473532d-16 2 2.0d0>
;;;
;;;   ;; y axis
;;;   (orient* (bounds 0 0 0 2 2 2) #(0 1 0))
;;;   ;; => #<BOUNDS 0 0 -2 2 2 0>
;;;   (orient* (bounds 0 0 0 2 2 2) #(0 -1 0))
;;;   ;; => #<BOUNDS 0 -2 0 2 0 2>
;;;   (rotate* (bounds 0 0 0 2 2 2) #(-1 0 0) (/ pi 2))
;;;   ;; => #<BOUNDS 0 0.0d0 -2.0d0 2 2.0d0 1.2246467991473532d-16>
;;;   (rotate* (bounds 0 0 0 2 2 2) #(1 0 0) (/ pi 2))
;;;   ;; => #<BOUNDS 0 -2.0d0 0.0d0 2 1.2246467991473532d-16 2.0d0>
(defun orient* (a v)
  (declare (bounds a)
           ((vector * 3) v))
  (when (porient-identity-p-into v)
    (return-from orient* a))
  (flet ((bound-real (bound)
           (let ((value (bound-value bound)))
             (if (infinityp value) (bound-complement bound) value)))
         ;; XXX Does complementing the result if only one of the initial bounds
         ;; is infinity make sense?
         ;; I don't think I have tested that case.
         (min* (l0 u0 number &rest numbers)
           (let ((bound (lbound (reduce #'extended-min numbers :initial-value number))))
             (if (or (infinityp (bound-value l0))
                     (infinityp (bound-value u0)))
                 (complement-bound bound) bound)))
         (max* (l0 u0 number &rest numbers)
           (let ((bound (ubound (reduce #'extended-max numbers :initial-value number))))
             (if (or (infinityp (bound-value l0))
                     (infinityp (bound-value u0)))
                 (complement-bound bound) bound))))
    (let ((lx (bounds-lx a))
          (ly (bounds-ly a))
          (lz (bounds-lz a))
          (ux (bounds-ux a))
          (uy (bounds-uy a))
          (uz (bounds-uz a))
          (vx (aref v 0))
          (vy (aref v 1))
          (vz (aref v 2)))
      (flet ((min/x (a b) (min* lx ux a b))
             (min/y (a b) (min* ly uy a b))
             (min/z (a b) (min* lz uz a b))
             (max/x (a b) (max* lx ux a b))
             (max/y (a b) (max* ly uy a b))
             (max/z (a b) (max* lz uz a b)))
        (let ((lx (bound-real lx))
              (ly (bound-real ly))
              (lz (bound-real lz))
              (ux (bound-real ux))
              (uy (bound-real uy))
              (uz (bound-real uz)))
          (cond
            ;; +x axis
            ((and (plusp vx) (zerop vy) (zerop vz))
             (let ((-lx (extended-negate lx))
                   (-ux (extended-negate ux)))
               (bounds (min/x lz uz) (min/y ly uy) (min/z -lx -ux)
                       (max/x lz uz) (max/y ly uy) (max/z -lx -ux))))
            ;; -x axis
            ((and (minusp vx) (zerop vy) (zerop vz))
             (let ((-lz (extended-negate lz))
                   (-uz (extended-negate uz)))
               (bounds (min/x -lz -uz) (min/y ly uy) (min/z lx ux)
                       (max/x -lz -uz) (max/y ly uy) (max/z lx ux))))
            ;; +y axis
            ((and (zerop vx) (plusp vy) (zerop vz))
             (let ((-ly (extended-negate ly))
                   (-uy (extended-negate uy)))
               (bounds lx (min/y lz uz) (min/z -ly -uy)
                       ux (max/y lz uz) (max/z -ly -uy))))
            ;; -y axis
            ((and (zerop vx) (minusp vy) (zerop vz))
             (let ((-lz (extended-negate lz))
                   (-uz (extended-negate uz)))
               (bounds lx (min/y -lz -uz) (min/z ly uy)
                       ux (max/y -lz -uz) (max/z ly uy))))
            ;; Could fall back on the actual orient operation, but would need to
            ;; handle all the infinities like in ROTATE*.
            ;;
            ;; FIXME At this point I might be able to.
            (t
             (rotate* a (multiple-value-bind (u v w) (cross/zp vx vy vz)
                          (make-array 3 :initial-contents (list u v w)))
                      (angle-between/z vx vy vz)))))))))

;;; A more complicated bounds computation:
#+(or)
(union*
 (move* (orient* (scale* (bounds -1 -1 (-inf) 1 1 (+inf)) 1/2) #(1 0 0)) #(0 -1 0))
 (move* (orient* (scale* (bounds -1 -1 (-inf) 1 1 (+inf)) 1/2) #(1 0 0)) #(0 1 0)))
;;; => #<BOUNDS -inf -3/2 (-1/2) +inf 3/2 (1/2)>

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
  (sdf-lambda macro)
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
  (parse-sdf function))

;;; Can parse forms consisting only of function or lambda calls, so use
;;; a lambda to have access to macros.
(eval-when (:compile-toplevel :load-toplevel :execute)
  (defun function-call-form-p (form)
    (destructuring-bind (head . rest) form
      (declare (ignore rest))
      (or (and (consp head)
               (eq 'lambda (first head)))
          (and (symbolp head)
               (fboundp head)
               (not (macro-function head))
               (not (special-operator-p head))))))

  (defun collect-free-variables (form)
    (labels ((variable-p (form)
               (and (symbolp form) (not (constantp form))))
             (recur (form)
               (cond ((atom form)
                      (if (variable-p form) `(,form) nil))
                     ((function-call-form-p form)
                      (destructuring-bind (head . rest) form
                        (declare (ignore head))
                        (loop for form in rest
                              nconc (recur form))))
                     (t (error "Cannot detect free variables in ~S." form)))))
      (remove-duplicates (recur form))))

  (defun unquote-free-variables (form keep-quoted)
    (labels ((recur (form)
               (cond ((atom form)
                      (if (find form keep-quoted) `',form form))
                     ((function-call-form-p form)
                      (destructuring-bind (head . rest) form
                        ``(,',head ,,@(loop for form in rest
                                            collect (recur form)))))
                     (t (error "Escaped cons form ~S is not a function call." form)))))
      (recur form))))

#+(or) (unquote-free-variables '(* x y) '(x))
#+(or) (unquote-free-variables 'x '(x))

;;; TODO Describe the grammar of OPERATION.
;;;
;;; Notes on syntax:
;;;
;;; (foo [args*]) is an operation form.
;;; If it contains no child operation forms, it is a function form.
;;;
;;; ((foo) [args*]) is a special function form, and can contain
;;; more forms, without being detected as a higher-order operation form.
;;;
;;; In particular, this allows ((foo)) to retrieve the function from the
;;; foo variable, (('foo)) to apply late binding, and ((#'foo)) which is
;;; identical to (foo).
;;;
;;; To escape arguments rather than functions, the syntax is the same
;;; except that the function name is nil, so (() (- d)).
;;;
;;; We cannot special-case QUOTE and FUNCTION to allow omitting the
;;; leading () for arguments, because ((-)) would not be the same as (()
;;; (-)).
;;;
;;; It would be possible to have an escape form for the function name —
;;; it is compatible with the current syntax, e.g., (((identity 'foo)))
;;; — but the usefulness is questionable, so it is not implemented.
;;;
;;; Note on inlining:
;;;
;;; If the primitive SDFs are defined as inline functions, SDF-LAMBDA
;;; will produce a fully inlined function.
;;; If for some reason that is undesirable, intermediate SDFs must be
;;; compiled separately.
;;; The reason for inlining is so the types are automatically detected.
;;;
;;; Limitation on escaped form evaluation:
;;;
;;; Currently they are not evaluated in the right order, so they had
;;; best be free of side effects.
;;;
;;; Limitation on treating outer anonymous functions as function forms
;;; (hopefully fixable):
;;;
;;; We cannot currently pass outer variables that are functions to be
;;; treated as a function operation, e.g.:
;;;
;;;   (funcall (let ((f #'sphere)) (sdf-lambda (p) (offset f 1))) #(0 0 0)) ; error
;;;   (funcall (let ((f #'sphere)) (sdf-lambda (p) (move f #(1 0 0)))) #(0 0 0)) ; function
;;;
;;; In particular, it is currently difficult to pass an anonymous SDF
;;; lambda to another SDF lambda.
;;; Currently, the only way to do so is to define a named SDF lambda via
;;; DEFINE-SDF.
;;;
;;; A few options are available to deal with this.
;;;
;;; We could special-case CL:FUNCALL, or some other symbol, to treat its
;;; argument as a function.
;;; This could have been used to handle CL:FUNCTION and CL:QUOTE
;;; transparently too, as in (FUNCALL #'SPHERE) and (FUNCALL 'SPHERE).
;;; It is the most general method.
;;;
;;; In order to pass anonymous SDF lambdas to an SDF lambda, we could
;;; have NAMED-SDF-LAMBDA, which would be like DEFINE-SDF but using FLET
;;; instead, or specially recognize SDF-LAMBDA as a function form (and
;;; while at it, LAMBDA too).
;;;
;;; Actually, there is another way: #'sphere right now is identical to
;;; (sphere), so maybe we could reuse FUNCTION to detect anonymous
;;; functions.
;;; It would just clash with usual Lisp expectations.
;;;
;;; Ah, actually, the FUNCTION and QUOTE syntax are limited in that they
;;; cannot be passed extra arguments, like in (foo x) -> (foo point x).
;;; This should probably be fixed.
;;; And then FUNCTION and QUOTE rejected, so that no special CL symbols
;;; are recognized, so as not to give more priority to them (I had
;;; considered escaping any forms starting with a CL symbol for the
;;; escaped form syntax, but it would be unfair to user symbols).
;;;
;;; My original comment on allowing QUOTE and FUNCTION is as follows,
;;; but it is evidently wrong, because all I need to allow late binding
;;; is a new operation that handles QUOTE, FUNCTION and local functions:
;;;
;;; QUOTE must be a special operation (i.e., not implemented as a
;;; user-defined macro and thus not passed the initial point argument)
;;; lest there be no way to specify late binding of a function, and to be
;;; consistent, FUNCTION is a special operation too.
;;; In other words #'fun is identical to (fun), but 'fun is not.
;;;
;;; Er, FUNCTION is the one that has to be implemented specially, since
;;; (FUNCTION (FOO SETF)) is allowed and would be detected as an
;;; operation.
;;;
;;; Locally redefining CL symbols is explicitly allowed, such that
;;; you can have, e.g., asterisk for intersection, so don't bother
;;; forbidding FUNCTION and QUOTE.
;;; It is less advisable to redefine them than other symbols, though.
;;;
;;; QUOTE could be handled transparently as the other operations,
;;; because it would be treated as a function since it cannot take forms as arguments,
;;; and cannot take more than o
;;;
;;; Limitation on lambda list syntax (easily fixable, just don't need it
;;; yet):
;;;
;;; The SDF lambda list cannot contain any lambda list keywords,
;;; just because I haven't bothered implementing it yet.
;;;
;;; Limitation on escaped forms (won't fix):
;;;
;;; They do not support any macros, because a code walker would be a
;;; large dependency, and anyway escaped forms are meant for simple math
;;; operations because they have to be evaluated each time they appear
;;; and thus are ideally CONSTANTP (we cannot move them out of the
;;; lambda's body because they could have side effects).
;;; Also, using an escaped LAMBDA allows macros, it is just unwieldy,
;;; and guaranteed to not be CONSTANTP because it has to be called in
;;; case of side effects, and also such complex operations are better
;;; bound separately.
;;; (For escaped forms containing lambda arguments, the &aux syntax will
;;; have to be supported.)
;;;
;;; Actually, it would be possible to extend the escaped form syntax to
;;; say when it should be extracted from the lambda, but the added
;;; complexity is not worth it when users can do so manually.
;;;
;;; Limitation on :COPY-POINT-P technique of mutation detection:
;;;
;;; The design feels like a kluge.
;;;
;;; Limitation on the indentation of local operations:
;;;
;;; They are optional, but this means that they cannot be automatically
;;; indented further than the operation itself.
;;; Oh well.
;;;
;;; BUG Value evaluation order:
;;;
;;; Values are evaluated outer to inner rather than inner to outer.
(defmacro expand-sdf-lambda (lambda-list &body body)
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
  (unless (loop for arg in lambda-list
                always (typep arg '(and symbol (not (member &optional &rest &key &allow-other-keys &aux)))))
    (error "Full lambda list syntax is currently unsupported."))
  ;; TODO: syntax check local-operations here
  (let ((local-operations (if (listp (caar body)) (reverse (pop body)) nil)) ; reverse so that later take precedence
        (declarations (if (and (listp (car body)) (eq 'declare (caar body))) (cdr (pop body)) nil)))
    (destructuring-bind (point . lambda-list-rest) lambda-list
      (declare (ignore lambda-list-rest))
      (labels ((operation-form-p (form) ; not a standard Lisp form, but a special, operation form
                 (and (consp form) (not (null (first form)))))
               (escaped-form-p (form)
                 ;; Example: (expand-sdf-lambda (p) (offset (sphere) (() (*))))
                 (and (consp form) (null (first form))
                      (cond ((endp (cddr form)) t)
                            (t (error "Trailing material in escaped ~S." form)))))
               ;; TODO: Better names for vars here, maybe better name for function-form-p, and maybe restructure.
               (function-form-p (form)  ; as opposed to higher-order operation
                 (and (operation-form-p form)
                      (notany #'operation-form-p (rest form))
                      (cond
                        ;; Case: (expand-sdf-lambda (p) (sphere))
                        ((atom (first form)) t)
                        ;; Cases:
                        ;;
                        ;;   (let ((f #'sphere)) (expand-sdf-lambda (p) () ((f))))
                        ;;   (eval `(expand-sdf-lambda (p) () ((,#'sphere))))
                        ;;   (expand-sdf-lambda (p) () (('sphere)))
                        ;;   (expand-sdf-lambda (p) () ((#'sphere)))
                        (t (destructuring-bind (name . args) (first form)
                             (unless (endp args)
                               (error "Trailing material in escaped function name ~S." (first form)))
                             (if (atom name) t
                                 (destructuring-bind (name* . args) name
                                   ;; We have to check these specifically because we cannot
                                   ;; (yet?) evaluate the function name form.
                                   (case name*
                                     ((function quote)
                                      (cond ((endp args) (error "Missing argument in ~S." name))
                                            ((endp (rest args)) t)
                                            (t (error "Too many arguments in ~S." name))))
                                     (t (error "Ill-formed escaped function name ~S." (first form)))))))))))
               (check-higher-order-operation (form)
                 (destructuring-bind (name . args) form
                   (declare (ignore args))
                   ;; Case: (expand-sdf-lambda (p) (sphere (move)))
                   (cond ((not (symbolp name))
                          (error "~S detected as higher-order operation but ~S is not a macro name." form name))
                         ((not (fboundp name))
                          (error "~S detected as higher-order operation but ~S is unbound." form name))
                         ((null (macro-function name))
                          (error "~S detected as higher-order operation but ~S is not a macro." form name))
                         ((special-operator-p name)
                          (error "~S detected as higher-order operation but ~S is a special operator." form name)))))
               (check-function-operation (form)
                 (labels ((check-function-name (name)
                            (cond
                              ((not (symbolp name))
                               (error "~S detected as plain function operation ~
                                       but ~S is not a permissible function name." form name))
                              ((not (fboundp name))
                               (error "~S detected as plain function operation but ~S is unbound." form name))
                              ((not (null (macro-function name)))
                               (error "~S detected as plain function operation but ~S is a macro." form name))
                              ((special-operator-p name)
                               (error "~S detected as plain function operation but ~S is a special operator." form name)))))
                   (destructuring-bind (name . args) form
                     (declare (ignore args))
                     (cond ((atom name)
                            ;; Case: (expand-sdf-lambda (p) (move))
                            (check-function-name name))
                           (t (destructuring-bind (name . args*) name
                                (declare (ignore args*))
                                ;; We cannot check if the name provided to QUOTE is the name
                                ;; of a function, because it may be rebound by the time
                                ;; the SDF is called.
                                (cond ((atom name)
                                       ;; Cases:
                                       ;;
                                       ;;   (let ((f 'move)) (expand-sdf-lambda (p) () ((f)))) ; BUG move not quoted
                                       ;;   (let ((f #'move)) (expand-sdf-lambda (p) () ((f))))
                                       ;;
                                       ;; The bug is analogous to that in EXPAND-OPERATION.
                                       ;; Nothing needs to be done here because the QUOTE case should be
                                       ;; allowed, and the FUNCTION case is already forbidden by the compiler,
                                       ;; though handling it here would standardize the error messages.
                                       nil)
                                      ((eq 'function (first name))
                                       ;; Case: (expand-sdf-lambda (p) () ((#'move)))
                                       (check-function-name (second name)))
                                      (t
                                       ;; Case: (expand-sdf-lambda (p) () (('move)))
                                       nil))))))))
               (lambda-arg-p (arg)
                 (and (symbolp arg) (find arg lambda-list)))
               ;; Maybe better name for 'operation arg'?
               ;; It's basically a non-operation form.
               (unquote-operation-arg (arg)
                 (unquote-free-variables
                  (if (escaped-form-p arg) (second arg) arg)
                  lambda-list))
               (unevaluatable-operation-arg-p (arg)
                 (if (escaped-form-p arg)
                     ;; Evaluatable: (let ((d 1)) (expand-sdf-lambda (p) (offset (sphere) (() (+ d)))))
                     ;; Unevaluatable: (expand-sdf-lambda (p d) (offset (sphere) (() (+ d))))
                     (some #'lambda-arg-p (collect-free-variables (second arg)))
                     ;; Evaluatable: (let ((d 1)) (expand-sdf-lambda (p d) (offset (sphere) d)))
                     ;; Unevaluatable: (expand-sdf-lambda (p d) (offset (sphere) d))
                     (lambda-arg-p arg)))
               ;; Unfortunately, local operations cannot cache intermediate values
               ;; because the point is modified in reverse order,
               ;; so even if we have a common SDF, the point will be modified before
               ;; calling the common SDF, so the SDF's value cannot be cached.
               (expand-local-operation (form local-operations)
                 (destructuring-bind (name . args) form
                   ;; Cases:
                   ;;
                   ;;   (expand-sdf-lambda (p) ((a sphere) (b a) (a b)) (a)) ; => sphere
                   ;;   (expand-sdf-lambda (p) ((b a) (a sphere)) (b)) ; => error
                   ;;   (expand-sdf-lambda (p) ((sphere cylinder) (cylinder sphere)) (union (sphere) (cylinder)))
                   ;;   ;; => (union cylinder cylinder)
                   (let ((entry (loop until (endp local-operations)
                                      do (let ((entry (pop local-operations)))
                                           (when (eq name (car entry))
                                             (return entry))))))
                     (if (null entry) form
                         (destructuring-bind (name definition) entry
                           (cond ((atom definition)
                                  ;; Case: (expand-sdf-lambda (p) ((.+ move)) (.+ (sphere) #(1 0 0)))
                                  (unless (and (symbolp definition) (not (constantp definition)))
                                    ;; Case: (expand-sdf-lambda (p) ((.+ t)) (.+ (sphere) #(1 0 0)))
                                    (error "~S is not the name of an operation." definition))
                                  (expand-local-operation (cons definition args) local-operations))
                                 (t
                                  ;; Case: (expand-sdf-lambda (p) ((s (sphere))) (s))
                                  (unless (null args)
                                    ;; Case: (expand-sdf-lambda (p) ((.+ (move))) (.+ (sphere) #(1 0 0)))
                                    ;;
                                    ;; TODO: Find better name than 'non-alias'.
                                    (error "Non-alias local operations, here ~S, cannot take arguments." name))
                                  definition)))))))
               (expand-local-operations-recursively (form)
                 #+(or) (expand-sdf-lambda (p) ; example
                          ((* intersection)
                           (.+ move)
                           (c cylinder)
                           (c/x (orient (c) #(1 0 0))))
                          (* (.+ (c/x) #(0 -1 0))
                             (.+ (c/x) #(0 1 0))))
                 (let ((form (expand-local-operation form local-operations)))
                   ;; Don't bother calling CHECK-FUNCTION-OPERATION; it gets called later.
                   (if (function-form-p form) form
                       (destructuring-bind (name . args) form
                         (cons name
                               (loop for arg in args
                                     collect (if (not (operation-form-p arg)) arg
                                                 (expand-local-operations-recursively arg))))))))
               ;; This is tricky.
               ;;
               ;; The (optimal) definitions of operations which need to
               ;; transform the point — before passing it to a signed
               ;; distance function — mutate it in-place, because in a
               ;; sequence of such operations, we need only protect the
               ;; point at the start.
               ;; However, if an operation is applied to two or more
               ;; operations, at least one of which is mutating, we need
               ;; to protect the point again.
               ;;
               ;; In other words, we want to know whether an operation
               ;; tree is mutating, and thus this function is called, in
               ;; only two situations: at the top of the initial tree,
               ;; i.e., on the very first operation form; and at the top
               ;; of each branch, i.e., child operation, of a branching
               ;; operation, i.e., one containing two or more child
               ;; operation forms.
               ;;
               ;; This means we can stop descending as soon as we know
               ;; an operation is mutating, and also when an operation
               ;; is branching, because we can rely on getting called on
               ;; each of the branches elsewhere.
               ;;
               ;; The implementations of the operations cannot protect
               ;; the point because they cannot know whether the point
               ;; has been previously protected (modulo passing
               ;; additional information to them somehow).
               ;; However, functions, i.e., operations without any child
               ;; operations, must protect the point, because they are
               ;; assumed to not mutate it.
               ;;
               ;; TODO: So I think that if we have a branching op,
               ;; we don't need to recursively call the :copy-point-p form.
               ;; In the macro impls themselves.
               ;; Which means when branching, we don't need to expand further,
               ;; because the function forms will not get called.
               ;;
               ;; FIXME So I changed something:
               ;; now the operations themselves have to call themselves, because
               ;; otherwise any constant folding operations they do will not get taken into
               ;; account; they'd have to expand out and replace the mutation-tree.
               ;; Basically that's annoying, and for now it works.
               ;; Eventually I might think of a better way, but the current way is nice in that
               ;; the user need not do anything specific except define the macro.
               ;; I will say the implementation is internal and that users are advised
               ;; not to define their own operations.
               ;; Later, when I have some define-op macro, I can provide one name to it
               ;; and then users will be able to call the operation just by that name directly.
               ;; It comes to the same I guess.
               ;;
               ;; Ok, when :copy-point-p, we say only whether the operation itself requires
               ;; copying the point.
               ;; Doesn't say anything about its children.
               ;; The problem is when the macro folds itself, we don't get
               ;; access to that here.
               ;; I think it might be simpler to provide a fun version...
               ;; Or some other way to register operations...
               ;; Or some way to define operations that does this all automatically.
               ;; That operation could take a mutating-p version of the op and a non.
               ;; To define the final macros.
               ;; Then whether internally it is two functions stored in a hash table,
               ;; or just the one macro, is up to the implementation.
               ;; So say that the current implementation of ops is internal, not to be touched.
               (expand-operation (form &optional produce-mutation-tree-p)
                 (destructuring-bind (name . args) form
                   (cond ((function-form-p form)
                          (check-function-operation form)
                          (let ((unquoted-args (loop for arg in args
                                                     collect (unquote-operation-arg arg))))
                            (if (atom name)
                                ;; Case: (expand-sdf-lambda (p) (sphere))
                                ``(,',name ,',point ,,@unquoted-args)
                                (destructuring-bind (name . args*) name
                                  (declare (ignore args*))
                                  (cond ((atom name)
                                         ;; Cases:
                                         ;;
                                         ;;   (let ((f 'sphere)) (expand-sdf-lambda (p) () ((f)))) ; BUG sphere not quoted
                                         ;;   (let ((f #'sphere)) (expand-sdf-lambda (p) () ((f))))
                                         (let ((name (unquote-free-variables name lambda-list)))
                                           ``(funcall ,,name ,',point ,,@unquoted-args)))
                                        ((eq 'function (first name))
                                         ;; Case: (expand-sdf-lambda (p) () ((#'sphere)))
                                         ``(,',(second name) ,',point ,,@unquoted-args))
                                        (t
                                         ;; Case: (expand-sdf-lambda (p) () (('sphere)))
                                         ``(funcall ',',(second name) ,',point ,,@unquoted-args)))))))
                         ;; Insert :COPY-POINT-P only in higher-order operations, because after expanding
                         ;; the escape forms, higher-order operations can be detected only by the presence
                         ;; of :COPY-POINT-P.
                         ;;
                         ;; Higher-order operation is one that can modify a function.
                         (t
                          (check-higher-order-operation form)
                          (eval `(,name
                                  :check-arguments
                                  ,@(loop for arg in args
                                          collect (if (operation-form-p arg) :operation :value))))
                          ;; One case of many: (expand-sdf-lambda (p) (complement (sphere)))
                          ``(,',name
                             ,',(if produce-mutation-tree-p :copy-point-p point)
                             ;; Cases (no copy, single leading copy, child copies):
                             ;;
                             ;;   (expand-sdf-lambda (p) (intersection (sphere) (cylinder)))
                             ;;   (expand-sdf-lambda (p) (move (scale (sphere) 2) #(1 0 0)))
                             ;;   (expand-sdf-lambda (p) (intersection (move (sphere) #(-1 0 0)) (move (sphere) #(1 0 0))))
                             ,,@(loop with branching-operation-p = (> (count-if #'operation-form-p args) 1)
                                      for arg in args
                                      collect (cond ((operation-form-p arg)
                                                     (if branching-operation-p
                                                         ;; No need for mutation tree because
                                                         ;; if will be produced at each branch in
                                                         ;; the /WITH-POINT version.
                                                         ;; And branching operations don't call their child operations.
                                                         (if produce-mutation-tree-p nil
                                                             (expand-operation/with-point arg))
                                                         (expand-operation arg produce-mutation-tree-p)))
                                                    (t (unquote-operation-arg arg)))))))))
               (expand-operation/with-point (operation)
                 (if (function-form-p operation)
                     (expand-operation operation)
                     ;; KLUGE: substitute any unevaluatable arguments with the point variable
                     ;; because it is a lambda argument and thus will not be unquoted.
                     ;; Then the macro operations test it via CONSTANTP and will ignore it
                     ;; if possible.
                     ;; This is useful in situations where the operation need not evaluate
                     ;; all its arguments to determine if it is an identity operation,
                     ;; like ROTATE.
                     ;;
                     ;; I don't think we need to call CHECK-HIGHER-ORDER-OPERATION before
                     ;; evaluating EXPAND-OPERATION because the latter calls the former itself.
                     `(if (eval ,(expand-operation
                                  (cons (first operation)
                                        (substitute-if point #'unevaluatable-operation-arg-p
                                                       (rest operation)))
                                  t))
                          `(with-local-sequence (,',point)
                             ,,(expand-operation operation))
                          ,(expand-operation operation)))))
        (destructuring-bind (operation) body
          (let ((operation (expand-local-operations-recursively operation)))
            ;; We need the double quoting to be able to constantly evaluate outer bindings, so
            ;; this macro cannot be defined to produce just the inner body, lest we walk it
            ;; again in SDF-LAMBDA, which would defeat the purpose of producing the body.
            ``(lambda ,',lambda-list
                ,@',(if (null declarations) '() `((declare ,@declarations)))
                ,,(expand-operation/with-point operation))))))))

#+(or)
(progn
  ;; These should all give the same disassembly, because the two moves are
  ;; converted into a nop, and so the point need not be copied.
  (disassemble (sdf-lambda* (p) (sphere)))
  (disassemble (sdf-lambda* (p) (move (move ((#'sphere)) #(0 -1 0)) #(0 1 0))))
  (disassemble (let ((d1 #(0 -1 0)) (d2 #(0 1 0)))
                 (sdf-lambda* (p) (move (move ((#'sphere)) d1) d2))))
  ;; This one should not, because D1 is non-constant in the lambda.
  (disassemble (let ((d2 #(0 1 0)))
                 (sdf-lambda* (p d1)
                   (declare ((simple-array double-float (3)) d1))
                   (move (move ((#'sphere)) d1) d2))))

  nil)

;;; TODO: Fix value evaluation order; they need to be moved to an inner LET.
;;; Should print inner, then outer.
#+(or)
(progn
  (funcall (sdf-lambda (point)
             (move (move (sphere) (() ((lambda () (format t "inner~%") #(0 -1 0)))))
                   (() ((lambda () (format t "outer~%") #(0 1 0))))))
           #(0 0 0))

  (funcall (let ((sphere (lambda (p x) (declare (ignore x)) (sphere p))))
             (sdf-lambda (point)
               (move (move ((sphere) (() ((lambda () (format t "super inner~%")))))
                           (() ((lambda () (format t "inner~%") #(0 -1 0)))))
                     (() ((lambda () (format t "outer~%") #(0 1 0)))))))
           #(0 0 0))

  nil)

;;; Functions cannot be passed F arguments, i.e., they cannot depend on
;;; the evaluation of another piece of code that uses the point, because
;;; that F has to be passed unevaluated.
;;; In other words, we know that we will never pass :copy-point-p to a
;;; function because it will not have any cons arguments except those
;;; escaped.
;;;
;;; In other words, functions must not modify the point (that's natural,
;;; anyway).
;;; If they wish to, then they must be defined as macros.
;;;
;;; The main advantage of the :copy-point-p method is that we don't need
;;; to register any operations.
;;; All the behavior is handled by one macro per operation, so no need
;;; to export any additional stuff.

(defmacro sdf-lambda (lambda-list &body body)
  `(values (compile nil (expand-sdf-lambda ,lambda-list ,@body))))

(defmacro define-sdf (name lambda-list &body body)
  `(progn
     (defun ,name ,lambda-list)
     (values (compile ',name (expand-sdf-lambda ,lambda-list ,@body)))))

;;; For any DSL, e.g., this one and Hierax's, it is important to allow
;;; the user to customize it, to make it more convenient to use.
;;; With these options, the user can define their own DSL without this
;;; package having to provide a definer macro.
;;;
;;; With this, I think the Lisp DSL can compete in verbosity with the
;;; others, especially if I give keyword args to the constructors.
(defmacro expand-sdf-lambda* (lambda-list &body body)
  (let ((local-operations (if (listp (caar body)) (pop body) nil))
        (declarations (if (and (listp (car body)) (eq 'declare (caar body))) (cdr (pop body)) nil)))
    `(expand-sdf-lambda ,lambda-list
       ((f* intersection) ; netgen does *+- for intersection, union, difference
        (f+ union)
        (f- difference)
        ($ offset)
        (@ shell)
        (.+ move)
        (.* scale)
        ,@local-operations)
       (declare (optimize speed)
                ((simple-array double-float (3)) ,(first lambda-list))
                ,@declarations)
       ,@body)))

(defmacro sdf-lambda* (lambda-list &body body)
  (let ((local-operations (if (listp (caar body)) (pop body) nil))
        (declarations (if (and (listp (car body)) (eq 'declare (caar body))) (cdr (pop body)) nil)))
    `(sdf-lambda ,lambda-list
       ((f* intersection) ; netgen does *+- for intersection, union, difference
        (f+ union)
        (f- difference)
        ($ offset)
        (@ shell)
        (.+ move)
        (.* scale)
        ,@local-operations)
       (declare (optimize speed)
                ((simple-array double-float (3)) ,(first lambda-list))
                ,@declarations)
       ,@body)))

(defmacro define-sdf* (name lambda-list &body body)
  (let ((local-operations (if (listp (caar body)) (pop body) nil))
        (declarations (if (and (listp (car body)) (eq 'declare (caar body))) (cdr (pop body)) nil)))
    `(define-sdf ,name ,lambda-list
       ((f* intersection) ; netgen does *+- for intersection, union, difference
        (f+ union)
        (f- difference)
        ($ offset)
        (@ shell)
        (.+ move)
        (.* scale)
        ,@local-operations)
       (declare (optimize speed)
                ((simple-array double-float (3)) ,(first lambda-list))
                ,@declarations)
       ,@body)))

;;; Keep original name while I port everything.
;;;
;;; To silence warnings via DECLARE, would need to put the DECLARE form
;;; into SDF-LAMBDA.
(defmacro make-sdf (operation)
  `(let ((*error-output* (make-broadcast-stream)))
     (values (compile nil (expand-sdf-lambda (point)
                            (declare (optimize speed)
                                     ((simple-array double-float (3)) point))
                            ,operation)))))

;;; TODO Mention which operations are inexact.

(defmacro define-foperation (name args docstring)
  `(progn
     (defun ,name ,args
       ,@(if (null docstring) '() `(,docstring))
       (make-sdf (,name ,@args)))
     (define-compiler-macro ,name ,args
       `(make-sdf (,',name ,,@args)))))

#+(or)
(progn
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
    `(make-sdf (difference ,f1 ,@fs))))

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

;;; ((STRING-NAME SYMBOL-NAME N-LEFT-ARGS RIGHT-ARG-TYPES KNOWN-BBOX/BBOX-OPERATION) ...)
;;;
;;; TODO Hash table?
(defparameter *sdf-operations*
  `(("sphere" sphere 0 () ,(bounds -1 -1 -1 1 1 1)) ; 1-sphere of 2-norm
    ("cylinder" cylinder 0 () ,(bounds -1 -1 (-inf) 1 1 (+inf)))
    ("box" box 0 () ,(bounds -1 -1 -1 1 1 1))  ; 1-sphere of infinity norm
    ("tpms.gyroid" gyroid 0 ())         ; G alias?
    ("tpms.d" d-surface 0 ())
    ("tpms.p" p-surface 0 ())
    ("tpms.iwp" iwp-surface 0 ())
    ("tpms.neovius" neovius 0 ())       ; C(P) alias?
    ("tpms.c-y" cy-surface 0 ())
    ("tpms.lidinoid" lidinoid 0 ())     ; L alias?
    ("tpms.octo" octo-surface 0 ())
    ("tpms.frd" frd-surface 0 ())
    ("tpms.s" s-surface 0 ())
    ("tpms.p-plus-c-p" p+cp-surface 0 ())
    ("tpms.split-p" split-p 0 ())
    ("tpms.f" f-surface 0 ())
    ("tpms.c-d" cd-surface 0 ())
    ("tpms.gprime" gp-surface 0 ())
    ("tpms.gprime2" gp2-surface 0 ())
    ("tpms.dprime" dp-surface 0 ())
    ("tpms.k" k-surface 0 ())
    ("tpms.c-s" cs-surface 0 ())
    ("tpms.y" y-surface 0 ())
    ("tpms.pmy" pmy-surface 0 ())
    ("tpms.c-pmy 0 ())" cpmy-surface 0 ())
    ("tpms.c-i2ystarstar" c-i2-y**-surface 0 ())
    ("tpms.w" w-surface 0 ())
    ("tpms.qstar" q*-surface 0 ())
    ("tpms.c-g" cg-surface 0 ())
    ("tpms.slotted-p" slotted-p 0 ())
    ;; The expression and file operations are different because they need
    ;; to fill the DSL manually.
    ;; Could extract the functions and simplify everything.
    ("expression" nil 0 (t))
    ("file" nil 0 (t))
    ("offset" offset 1 (number) offset*)
    ("shell" shell 1 (number) shell*)
    ("move" move 1 (vector) move*)
    ("scale" scale 1 ((or number vector)) scale*)
    ("rotate" rotate 1 (vector number) rotate*)
    ("orient" orient 1 (vector) orient*)
    ("complement" complement 1 () complement*)
    ("union" union 2 () union*)
    ("intersection" intersection 2 () intersection*)
    ("difference" difference 2 () difference*)))

;;; Could improve the error message on empty string,
;;; especially when parsing from command-line arguments.
(defun parse-number* (string)
  (handler-case (eval (parse-arithmetic string))
    (error ()
      (error "~S is not a number." string))))

(defun parse-vector (string &optional (length 3))
  (let ((result (coerce (loop for start = 0 then (1+ end)
                              for end = (position #\, string :start start)
                              for number = (subseq string start end)
                              do (when (zerop (length number))
                                   (error "Empty component in vector ~S." string))
                              collect (handler-case (parse-number* number)
                                        (error ()
                                          (error "~S is not a number in vector ~S."
                                                 number string)))
                              until (null end))
                        'vector)))
    (unless (= (length result) length)
      (let ((diff (- (length result) length)))
        (error "~S has ~A too ~:[few~;many~] components."
               string (abs diff) (plusp diff))))
    result))

(defun parse-operation-argument (string type)
  (cond
    ((eq type t) string)
    ((eq type 'number) (parse-number* string))
    ((eq type 'vector) (parse-vector string))
    ((equal type '(or number vector))
     (if (find #\, string)
         (parse-vector string 3)
         (parse-number* string)))
    (t (error "Operation argument type ~S is unknown." type))))

;;; Identical to that in CESOGEN-CLI.
(defun words (string)
  "Split STRING into words."
  (let ((index 0)
        (length (length string))
        (buffer (make-string-output-stream)))
    (labels ((consume ()
               (if (< index length)
                   (prog1 (char string index)
                     (incf index))
                   nil))
             (whitespacep (char)
               (case char
                 (#.(remove-duplicates
                     '(#\Space #\Tab #\Return #\Linefeed #\Newline))
                  t)
                 (t nil)))
             (word ()
               (let ((word (get-output-stream-string buffer)))
                 (if (plusp (length word))
                     (list word)
                     nil))))
      (loop for char = (consume)
            when (null char)
              append (word)
              and do (loop-finish)
            if (whitespacep char)
              append (word)
            else
              do (case char
                   ((#\" #\')
                    (loop with quote = char
                          with start = (1- index)
                          for char = (consume)
                          when (null char)
                            do (error "Unclosed ~A quote in string from ~S."
                                      (ecase quote (#\" "double") (#\' "single"))
                                      (subseq string start))
                          until (eql char quote)
                          do (when (eql char #\\)
                               (setf char (consume))
                               (when (null char)
                                 (error "Trailing backslash in ~S."
                                        (if (> (length string) 32)
                                            (concatenate 'string (subseq string 0 32) "...")
                                            string))))
                             (write-char char buffer)))
                   (t
                    (when (eql char #\\)
                      (setf char (consume))
                      (when (null char)
                        (error "Trailing backslash in ~S."
                               (if (> (length string) 32)
                                   (concatenate 'string (subseq string 0 32) "...")
                                   string))))
                    (write-char char buffer)))))))

;;; The DSL is something like:
;;;
;;;   sdf [op arg ...] ... boolean-op
;;;
;;; SDFs are always to the left of operations, and other arguments are
;;; to the right, so it is a mixfix language.
(defun parse-sdf (input &optional explicit-bbox)
  (let ((words (etypecase input
                 (list input)
                 (string (words input))))
        (sdfs '())
        (sdfs-list '())
        (bboxes (if (null explicit-bbox) '() (list explicit-bbox)))
        (*read-default-float-format* 'double-float))
    ;; Case: (parse-sdf "")
    (when (endp words)
      (error "No SDF provided."))
    (labels ((peek () (first words))
             (consume () (pop words)))
      (loop for word = (consume) until (null word) do
        (let ((entry (assoc word *sdf-operations* :test #'equal)))
          (when (null entry)
            (error "~S is not an operation." word))
          (destructuring-bind (operation n-left right-types &optional bbox)
              (rest entry)
            (multiple-value-bind (word-args op-args)
                ;; Failing cases:
                ;;
                ;;   (parse-sdf "box move")
                ;;   (parse-sdf "box move box")
                ;;   (parse-sdf "box move 1")
                ;;   (parse-sdf "box move 1,2,3,4")
                ;;   (parse-sdf "box move ,,")
                ;;   (parse-sdf "box move a,b,c")
                ;;   (parse-sdf "box scale box")
                ;;   (parse-sdf '("expression" ""))
                ;;   (parse-sdf '("file" ""))
                ;;
                ;; The error messages could be improved; in particular,
                ;; it is unclear which argument is referred to, especially
                ;; when the offending word is the name of an operation.
                ;; For example, they could mention the surrounding operation,
                ;; and even print a usage message, like "SDF move D",
                ;; which would require annotating the parameter names in
                ;; *SDF-OPERATIONS*.
                (loop for right-type in right-types
                      for word-arg = (consume)
                      do (when (null word-arg)
                           (error "Operation ~S takes ~D right argument~:*~P."
                                  word (length right-types)))
                      collect word-arg into word-args
                      collect (parse-operation-argument word-arg right-type) into op-args
                      finally (return (values word-args op-args)))
              (cond
                ;; Cases:
                ;;
                ;;   (parse-sdf "expression x+y+z")
                ;;   (parse-sdf "expression x+y+z move 1,0,0")
                ;;
                ;; Maybe EXPRESSION and FILE should be first-class operations, i.e.,
                ;; with macros, and then we can consolidate these cases with the last.
                ((equal word "expression")
                 (assert (zerop n-left))
                 (let ((expression (first op-args)))
                   (push `((,(equation expression))) sdfs)
                   (push expression sdfs-list))
                 (when (null explicit-bbox)
                   ;; Do not bother trying to compute it.
                   (push (bounds (-inf) (-inf) (-inf) (+inf) (+inf) (+inf)) bboxes)))
                ;; Passing cases:
                ;;
                ;;   (parse-sdf "file /tmp/example.ply")
                ;;   (parse-sdf "file /tmp/example.ply move 1,0,0")
                ;;
                ;; Failing cases:
                ;;
                ;;   (parse-sdf "file /tmp/example")
                ;;   (parse-sdf "file /tmp/example.unknown")
                ((equal word "file")
                 (assert (zerop n-left))
                 (let* ((file (first op-args))
                        (type (pathname-type file)))
                   (cond ((null type)
                          (error "Format of mesh ~S is undetermined." file))
                         ((let ((ext (string-downcase (pathname-type file))))
                            (not (or (equal ext "obj")
                                     (equal ext "off")
                                     (equal ext "ply")
                                     (equal ext "stl"))))
                          (error "Format of mesh ~S is unsupported." file)))
                   (let ((mesh (serdes:deserialize
                                (pathname-utils:parse-native-namestring file))))
                     (push `((,(proximity:distance-function mesh))) sdfs)
                     (push file sdfs-list)
                     (when (null explicit-bbox)
                       (push (apply #'bounds (coerce (mesh:bounds mesh) 'list))
                             bboxes)))))
                ;; Cases:
                ;;
                ;;   (parse-sdf "box")
                ;;   (parse-sdf "box complement")
                ;;   (parse-sdf "box move 1,0,0")
                ;;   (parse-sdf "sphere cylinder intersection")
                ;;   (parse-sdf "complement")
                (t
                 (assert (not (null operation)))
                 (cond
                   ((and (zerop n-left) (endp right-types))
                    (push `(,operation) sdfs)
                    (push `(,operation) sdfs-list)
                    (when (null explicit-bbox)
                      (push (if (not (null bbox)) bbox
                                (bounds (-inf) (-inf) (-inf) (+inf) (+inf) (+inf)))
                            bboxes)))
                   (t
                    (loop with popped-sdfs = '()
                          with popped-sdfs-list = '()
                          with popped-bboxes = '()
                          repeat n-left
                          do (when (endp sdfs)
                               (error "Operation ~S takes ~D left SDFs." word n-left))
                             (push (pop sdfs) popped-sdfs)
                             (push (pop sdfs-list) popped-sdfs-list)
                             (when (null explicit-bbox)
                               (push (pop bboxes) popped-bboxes))
                          finally (push `(,operation ,@popped-sdfs ,@op-args) sdfs)
                                  (push `(,operation ,@popped-sdfs-list ,@word-args) sdfs-list)
                                  (when (null explicit-bbox)
                                    (push (apply bbox (append popped-bboxes op-args)) bboxes)))))))))))
      ;; Case: (parse-sdf "box box")
      (unless (endp (rest sdfs))
        (error "Stack left with ~D SDFs." (length sdfs)))
      (values (first sdfs) (first bboxes) (first sdfs-list)))))

#+(or)
(progn
  (generate-sdf "box")
  (parse-sdf "box sphere intersection")
  (parse-sdf "box move 1,0,0")

  (parse-sdf "file /home/paul/.cache/cesogen/bunny.off")
  (parse-sdf "tpms.d tpms.gyroid move 1,1,1 intersection rotate 1,0,0 1.2")

  nil)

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
