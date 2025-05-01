;;;; tpms.lisp — TPMS-like solids
;;;;
;;;; SPDX-FileCopyrightText: Copyright (c) 2022-2023, 2025 Paul A. Patience <paul@apatience.com>
;;;; SPDX-License-Identifier: MIT

;;;* Package definition

(uiop:define-package #:cesogen/tpms
  (:documentation "TPMS-like solids.
See @CESOGEN-TPMS.")
  (:use #:common-lisp)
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
;;;** Helpers

;;; FIXME Name, docstring? Only one binary arithmetic operation supported.
(eval-when (:compile-toplevel :load-toplevel :execute)
  (defun trig-expression (string x y z)
    "

```cl
(trig-expression \"sx\" 'x 'y 'z)     ; => (SIN X)
(trig-expression \"cx\" 'x 'y 'z)     ; => (COS X)
(trig-expression \"s2x\" 'x 'y 'z)    ; => (SIN (* 2 X))
(trig-expression \"c2x\" 'x 'y 'z)    ; => (COS (* 2 X))
(trig-expression \"sx+y\" 'x 'y 'z)   ; => (SIN (+ X Y))
(trig-expression \"cx-y\" 'x 'y 'z)   ; => (COS (- X Y))
(trig-expression \"s2x+y\" 'x 'y 'z)  ; => (SIN (+ (* 2 X) Y))
(trig-expression \"cx-2y\" 'x 'y 'z)  ; => (COS (- X (* 2 Y)))
(trig-expression \"s2x+2y\" 'x 'y 'z) ; => (SIN (+ (* 2 X) (* 2 Y)))
```"
    (flet ((trig-from-char (char)
             (ecase char
               (#\s 'sin)
               (#\c 'cos)))
           (arith-from-char (char)
             (ecase char
               (#\+ '+)
               (#\- '-)))
           (var-from-char (char)
             (ecase char
               (#\x x)
               (#\y y)
               (#\z z))))
      (let ((index 0)
            (length (length string)))
        (labels ((morep ()
                   (< index length))
                 (peek ()
                   (if (morep) (char string index) nil))
                 (consume ()
                   (if (morep) (prog1 (char string index) (incf index)) nil))
                 (consume-integer ()
                   (multiple-value-bind (integer end)
                       (parse-integer string :start index :junk-allowed t)
                     (setf index end)
                     integer)))
          (let ((trig nil)
                (a nil)
                (u nil)
                (arith nil)
                (b nil)
                (v nil))
            (setf trig (trig-from-char (consume)))
            (when (digit-char-p (peek))
              (setf a (consume-integer)))
            (setf u (var-from-char (consume)))
            (when (morep)
              (setf arith (arith-from-char (consume)))
              (when (digit-char-p (peek))
                (setf b (consume-integer)))
              (setf v (var-from-char (consume))))
            (assert (>= index length))
            (let* ((au (if (null a) u `(* ,a ,u)))
                   (bv (cond ((null arith) nil)
                             ((null b) v)
                             (t `(* ,b ,v))))
                   (au+bv (if (null arith) au `(,arith ,au ,bv))))
              `(,trig ,au+bv))))))))

;;; TODO: Fix docstring, maybe better name.
(defmacro with-trig ((point &rest vars) &body body)
  "Bind the results of trigonometric operations.
X, Y and Z are specified in turns.
SIN-X, SIN-Y, SIN-Z, etc., are symbols that name variables to which the
results of the corresponding trigonometric operations are bound.
If they're missing or NIL, the operations are skipped."
  (let* ((point-var (gensym (string 'point)))
         (x-var (gensym (string 'x)))
         (y-var (gensym (string 'y)))
         (z-var (gensym (string 'z)))
         (vars (remove-duplicates vars))
         (var-strings (loop for var in vars collect (string-downcase (string var))))
         (want-x (loop for string in var-strings thereis (find #\x string)))
         (want-y (loop for string in var-strings thereis (find #\y string)))
         (want-z (loop for string in var-strings thereis (find #\z string)))
         (var-exprs (loop for string in var-strings collect (trig-expression string x-var y-var z-var))))
    `(let* ((,point-var ,point)
            ,@(if want-x `((,x-var (* (aref ,point-var 0) (float ,(* 2 pi) (aref ,point-var 0))))) '())
            ,@(if want-y `((,y-var (* (aref ,point-var 1) (float ,(* 2 pi) (aref ,point-var 1))))) '())
            ,@(if want-z `((,z-var (* (aref ,point-var 2) (float ,(* 2 pi) (aref ,point-var 2))))) '())
            ;; Another possible optimization is to bind (* 2 X),
            ;; (* 2 Y), etc., if they are repeated.
            ;; But that may not be worth it, if it even actually
            ;; improves performance.
            ,@(loop for var in vars
                    for expr in var-exprs
                    collect `(,var ,expr)))
       ,@body)))

;;;** TPMS-like SDFs
;;;
;;; The equations for the lattices are from
;;; <https://github.com/jwf23/Equation-Based-Lattice-Structure-Dataset>.
;;; See also
;;; <https://kenbrakke.com/evolver/examples/periodic/periodic.html>.

(pax:defsection @tpms-sdfs (:title "TPMS-like SDFs")
  (gyroid function)
  (d function)
  (p function)
  (iwp function)
  (neovius function)
  (c-y function)
  (lidinoid function)
  (octo function)
  (frd function)
  (s function)
  (p-plus-c-p function)
  (split-p function)
  (f function)
  (c-d function)
  (gprime function)
  (gprime2 function)
  (dprime function)
  (k function)
  (c-s function)
  (y function)
  (pmy function)
  (c-pmy function)
  (c-i2ystarstar function)
  (w function)
  (qstar function)
  (c-g function)
  (slotted-p function))

(declaim (inline gyroid))
(defun gyroid (point)
  "Evaluate Schoen's G (gyroid) surface at POINT.
The unit cell is of size 1×1×1."
  (with-trig (point sx sy sz
                    cx cy cz)
    (+ (* cx sy) (* cy sz) (* cz sx))))

(declaim (inline d))
(defun d (point)
  "Evaluate Schwarz's D (diamond) surface at POINT.
The unit cell is of size 1×1×1."
  (with-trig (point sx sy sz
                    cx cy cz)
    (+ (* sx sy sz) (* cx sy cz) (* cy sz cx) (* cz sx cy))))

(declaim (inline p))
(defun p (point)
  "Evaluate Schwarz's P (primitive) surface at POINT.
The unit cell is of size 1×1×1."
  (with-trig (point cx cy cz)
    (+ cx cy cz)))

(declaim (inline iwp))
(defun iwp (point)
  "Evaluate Schoen's I-WP surface at POINT.
The unit cell is of size 1×1×1."
  (with-trig (point cx cy cz c2x c2y c2z)
    (- (* 2 (+ (* cx cy) (* cy cz) (* cz cx)))
       (+ c2x c2y c2z))))

(declaim (inline neovius))
(defun neovius (point)
  "Evaluate Neovius's surface at POINT.
The unit cell is of size 1×1×1."
  (with-trig (point cx cy cz)
    (+ (* 4 cx cy cz) (* 3 (+ cx cy cz)))))

(declaim (inline c-y))
(defun c-y (point)
  "Evaluate the Fischer-Koch C(Y) surface at POINT.
The unit cell is of size 1×1×1."
  (with-trig (point sx sy sz s2x s2y s2z
                    cx cy cz)
    (+ (- (* sx sy sz)) (* s2x sy) (* s2y sz) (* s2z sx)
       (- (* cx cy cz)) (* cx s2y) (* cy s2z) (* cz s2x))))

(declaim (inline lidinoid))
(defun lidinoid (point)
  "Evaluate the lidinoid surface at POINT.
The unit cell is of size 1×1×1."
  (with-trig (point sx sy sz s2x s2y s2z
                    cx cy cz c2x c2y c2z)
    (+ (* s2x cy sz) (* s2y cz sx) (* s2z cx sy)
       (- (+ (* c2x c2y) (* c2y c2z) (* c2z c2x)))
       3/10)))

(declaim (inline octo))
(defun octo (point)
  "Evaluate Schoen's O,C-TO surface at POINT.
The unit cell is of size 1×1×1."
  (with-trig (point cx cy cz)
    (+ (* 3/5 (+ (* cx cy) (* cy cz) (* cz cx)))
       (* -2/5 (+ cx cy cz))
       1/4)))

(declaim (inline frd))
(defun frd (point)
  "Evaluate Schoen's F-RD surface at POINT.
The unit cell is of size 1×1×1."
  (with-trig (point cx cy cz c2x c2y c2z)
    (+ (* 8 cx cy cz) (* c2x c2y c2z)
       (- (+ (* c2x c2y) (* c2y c2z) (* c2z c2x))))))

(declaim (inline s))
(defun s (point)
  "Evaluate the Fischer-Koch S surface at POINT.
The unit cell is of size 1×1×1."
  (with-trig (point sx sy sz
                    cx cy cz c2x c2y c2z)
    (+ (* c2x sy cz) (* c2y sz cx) (* c2z sx cy))))

(declaim (inline p-plus-c-p))
(defun p-plus-c-p (point)
  "Evaluate the P+C(P) surface at POINT.
The unit cell is of size 1×1×1."
  (with-trig (point cx cy cz c2x c2y c2z c3x c3y c3z)
    (+ (* 3/10 cx cy cz)
       (* 1/10 c2x c2y c2z)
       (* 2/10 (+ cx cy cz))
       (* 1/10 (+ c2x c2y c2z))
       (* 5/100 (+ c3x c3y c3z))
       (* 1/10 (+ (* cx cy) (* cy cz) (* cz cx))))))

(declaim (inline split-p))
(defun split-p (point)
  "Evaluate the split P surface at POINT.
The unit cell is of size 1×1×1."
  (with-trig (point sx sy sz s2x s2y s2z
                    cx cy cz c2x c2y c2z)
    (+ (* 11/10 (+ (* s2x cy sz) (* s2y cz sx) (* s2z cx sy)))
       (* -1/5 (+ (* c2x c2y) (* c2y c2z) (* c2z c2x)))
       (* -2/5 (+ c2x c2y c2z)))))

(declaim (inline f))
(defun f (point)
  "Evaluate the F surface at POINT.
The unit cell is of size 1×1×1."
  (with-trig (point cx cy cz)
    (* cx cy cz)))

(declaim (inline c-d))
(defun c-d (point)
  "Evaluate Schoen's C(D) surface at POINT.
The unit cell is of size 1×1×1."
  (with-trig (point sz s3z sx+y s3x-y sx-3y
                    cz c3z cx-y c3x+y cx+3y)
    (+ (* c3x+y cz) (* s3x-y (- sz))
       (* cx+3y cz) (* sx-3y sz)
       (* cx-y c3z) (* sx+y (- s3z)))))

(declaim (inline gprime))
(defun gprime (point)
  "Evaluate the G′ surface at POINT.
The unit cell is of size 1×1×1."
  (with-trig (point sx sy sz s2x s2y s2z
                    cx cy cz)
    (+ (* s2x cy sz) (* s2y cz sx) (* s2z cx sy) 32/100)))

(declaim (inline gprime2))
(defun gprime2 (point)
  "Evaluate the G′₂ surface at POINT.
The unit cell is of size 1×1×1."
  (with-trig (point sx sy sz s2x s2y s2z
                    cx cy cz c2x c2y c2z)
    (+ (* 5 (+ (* s2x cy sz) (* s2y cz sx) (* s2z cx sy)))
       (* c2x c2y) (* c2y c2z) (* c2z c2x))))

(declaim (inline dprime))
(defun dprime (point)
  "Evaluate the D′ surface at POINT.
The unit cell is of size 1×1×1."
  (with-trig (point sx sy sz s2x s2y s2z
                    cx cy cz)
    (+ (* 1/2 (+ (* cx cy cz) (* sx cy sz) (* sy cz sx) (* sz cx sy)))
       (* -1/2 (+ (* s2x s2y) (* s2y s2z) (* s2z s2x)))
       -1/5)))

(declaim (inline k))
(defun k (point)
  "Evaluate Karcher's K surface at POINT.
The unit cell is of size 1×1×1."
  (with-trig (point cx cy cz c2x c2y c2z)
    (+ (* 3/10 (+ cx cy cz (* cx cy) (* cy cz) (* cz cx)))
       (* -2/5 (+ c2x c2y c2z))
       1/5)))

(declaim (inline c-s))
(defun c-s (point)
  "Evaluate the C(S) surface at POINT.
The unit cell is of size 1×1×1.

Note that this is not the Fischer-Koch C(S) which was determined to be
the same as the P surface."
  (with-trig (point sx sy sz s2x s2y s2z s3x s3y s3z
                    cx cy cz c2x c2y c2z c3x c3y c3z)
    (+ c2x c2y c2z
       (* 2 (+ (* s2x cy s3z) (* s2y cz s3x) (* s2z cx s3y)
               (* s2x c3y sz) (* s2y c3z sx) (* s2z c3x sy))))))

(declaim (inline y))
(defun y (point)
  "Evaluate the Fischer-Koch Y surface at POINT.
The unit cell is of size 1×1×1."
  (with-trig (point sx sy sz s2x s2y s2z
                    cx cy cz)
    (+ (* sx sy sz) (* cx s2y) (* cy s2z) (* cz s2x)
       (* cx cy cz) (* s2x sy) (* s2y sz) (* s2z sx))))

(declaim (inline pmy))
(defun pmy (point)
  "Evaluate the ±Y surface at POINT.
The unit cell is of size 1×1×1."
  (with-trig (point sx sy sz s2x s2y s2z
                    cx cy cz)
    (+ (* 2 cx cy cz) (* s2x sy) (* s2y sz) (* s2z sx))))

(declaim (inline c-pmy))
(defun c-pmy (point)
  "Evaluate the C(±Y) surface at POINT.
The unit cell is of size 1×1×1."
  (with-trig (point sx sy sz s2x s2y s2z
                    cx cy cz)
    (+ (* -2 cx cy cz) (* s2x sy) (* s2y sz) (* s2z sx))))

(declaim (inline c-i2ystarstar))
(defun c-i2ystarstar (point)
  "Evaluate the C(I₂-Y**) surface at POINT.
The unit cell is of size 1×1×1."
  (with-trig (point sx sy sz s2x s2y s2z
                    cx cy cz c2x c2y c2z)
    (+ (* 2 (* s2x cy sz) (* s2y cz sx) (* s2z cx sy))
       (* c2x c2y) (* c2y c2z) (* c2z c2x))))

(declaim (inline w))
(defun w (point)
  "Evaluate the W surface at POINT.
The unit cell is of size 1×1×1."
  (with-trig (point cx cy cz c2x c2y c2z)
    (- (+ (* c2x cy) (* c2y cz) (* c2z cx))
       (+ (* cx c2y) (* cy c2z) (* cz c2x)))))

(declaim (inline qstar))
(defun qstar (point)
  "Evaluate the Q* surface at POINT.
The unit cell is of size 1×1×1."
  (with-trig (point sz cx cy cz cx-y)
    (+ (* (- cx (* 2 cy)) cz)
       ;; TODO Merge the sign in?
       (- (* (sqrt 3) sz (- cx-y cx)))
       (* cx-y cz))))

(declaim (inline c-g))
(defun c-g (point)
  "Evaluate the C(G) surface at POINT.
The unit cell is of size 1×1×1."
  (with-trig (point sx sy sz s3x s3y s3z
                    cx cy cz c3x c3y c3z)
    (+ (* 3 (+ (* sx cy) (* sy cz) (* sz cx)))
       (* 2 (+ (* s3x cy) (* s3y cz) (* s3z cx)))
       (* -2 (+ (* sx c3y) (* sy c3z) (* sz c3x))))))

(declaim (inline slotted-p))
(defun slotted-p (point)
  "Evaluate the slotted P surface at POINT.
The unit cell is of size 1×1×1."
  (with-trig (point cx cy cz c2x c2y c2z)
    (- (+ (* -2 (+ (* cx cy) (* cy cz) (* cz cx)))
          (* -2 (+ c2x c2y c2z))
          (* c2x cy) (* c2y cz) (* c2z cx))
       (+ (* cx c2y) (* cy c2z) (* cz c2x)))))
