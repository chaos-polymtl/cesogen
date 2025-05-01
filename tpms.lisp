;;;; tpms.lisp — TPMS-like solids
;;;;
;;;; SPDX-FileCopyrightText: Copyright (c) 2022-2023, 2025 Paul A. Patience <paul@apatience.com>
;;;; SPDX-License-Identifier: MIT

;;;* Package definition

(uiop:define-package #:cesogen/tpms
  (:documentation "TPMS-like solids.
See @CESOGEN-TPMS.")
  (:use #:common-lisp)
  (:local-nicknames (#:a #:alexandria))
  (:import-from #:introspect-environment)
  (:import-from #:mgl-pax))
(in-package #:cesogen/tpms)

;;;* Documentation

;;; The following resources describe many triply periodic (and other)
;;; minimal surfaces:
;;;
;;; - http://facstaff.susqu.edu/brakke/evolver/examples/periodic/periodic.html
;;; - https://minimalsurfaces.blog/

(pax:defsection @cesogen-tpms (:title "TPMS-like solids")
  (@tpms-sdfs pax:section))

;;;* Implementation
;;;** Macros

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

;;;** TPMS-like SDFs
;;;
;;; The equations for the lattices are from
;;; <https://github.com/jwf23/Equation-Based-Lattice-Structure-Dataset>.
;;; See also
;;; <https://kenbrakke.com/evolver/examples/periodic/periodic.html>.

(pax:defsection @tpms-sdfs (:title "TPMS-like SDFs")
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
