;;;; serdes.lisp — Serializing and deserializing meshes
;;;;
;;;; SPDX-FileCopyrightText: Copyright (c) 2022-2024 Paul A. Patience <paul@apatience.com>
;;;; SPDX-License-Identifier: MIT

;;;* Package definition

(uiop:define-package #:cesogen/serdes
  (:documentation "Serializing and deserializing meshes.
See @CESOGEN-SERDES.")
  (:use #:common-lisp)
  (:local-nicknames (#:mesh #:cesogen/mesh)
                    (#:a #:alexandria))
  (:import-from #:alexandria #:array-length)
  (:import-from #:nibbles)
  (:import-from #:mgl-pax #:defsection))
(in-package #:cesogen/serdes)

;;;* Documentation

(defsection @cesogen-serdes (:title "Serializing and deserializing meshes")
  (serialize function)
  (deserialize function))

;;;* Implementation
;;;
;;; Everywhere in the ambiguously specified formats, CR, LF and CRLF are
;;; accepted, but must be consistent throughout the file to allow line
;;; number reporting to be more logical and also to be consistent with
;;; formats where that is otherwise required, e.g., binary PLY.
;;; Inconsistent line separators are rejected.

;;;** Helpers

(deftype array-index ()
  '(unsigned-byte 32))

;;; Opening a stream with :ELEMENT-TYPE :DEFAULT in SBCL results in a
;;; bivalent stream, for which STREAM-ELEMENT-TYPE returns 'CHARACTER.
;;; (Clasp's default element type is also 'CHARACTER.)
;;; The bivalent parsers will succeed only on Clasp or implementations
;;; with SBCL-like bivalent streams, though no compilation error is
;;; signaled on incompatible implementations because I have not tested
;;; them.

(defun ensure-character-stream (stream)
  #+clasp
  (setf (stream-element-type stream) 'character)
  #-clasp
  (unless (subtypep (stream-element-type stream) 'character)
    (error "~@<Expected character stream, got ~S stream.~:@>"
           (stream-element-type stream))))

(defun ensure-binary-stream (stream)
  #+clasp
  (setf (stream-element-type stream) '(unsigned-byte 8))
  #-clasp
  (unless (subtypep (stream-element-type stream) '(unsigned-byte 8))
    (error "~@<Expected octet stream, got ~S stream.~:@>"
           (stream-element-type stream))))

(defun ensure-bivalent-binary-stream (stream)
  #+clasp
  (setf (stream-element-type stream) '(unsigned-byte 8))
  #-clasp                     ; Hope that they are bivalent like SBCL's.
  nil)

(defun eol-name (char)
  "Return a suitable name for the end-of-line CHAR as a string."
  #.`(ecase char
       ,@(loop for char in (remove-duplicates '(#\Return #\Linefeed #\Newline))
               collect `(,char ,(cdr (assoc char `((#\Return . "CR")
                                                   (#\Linefeed . "LF")
                                                   (#\Newline . ,(prin1-to-string char)))))))))

;;; For parsing from octet streams.
#+(or)
(macrolet ((buffer= (string buffer-end)
             (assert (stringp string))
             (a:once-only (buffer-end)
               `(and (eql ,buffer-end ,(length string))
                     (loop for i below buffer-end
                           always (eql (aref buffer i)
                                       (aref ,(map 'vector #'char-code string) i))))))))

;;;** Read characters

;;; FIXME Make string type string and check if inline makes it be optimized to the same thing.

(declaim (ftype (function (function
                           (simple-array character (*))
                           stream
                           &key (:eof-error t) (:eof-value t)
                           (:start array-length) (:end (or null array-length))
                           (:skip-leading (or null function)))
                          (values t (or null character) &optional))
                read-chars-into-until))
(declaim (inline read-chars-into-until))
(defun read-chars-into-until (pred string stream &key (eof-error t) eof-value
                                                        (start 0) end skip-leading)
  "Read characters from STREAM into STRING until PRED returns non-NIL.
PRED is called on each character read.
Return as multiple values the first position (from START) in STRING that
was not updated (like CL:READ-SEQUENCE) and the character matched by
PRED (or NIL if STRING is full or end of file occurred after reading at
least one character into STRING).

START and END are the bounding indices of STRING; unless START subceeds
END, no characters are read.
STRING's fill pointer, if any, is ignored.
If the SKIP-LEADING predicate is provided, characters matched by it are
skipped until the first non-matching character is encountered, after
which PRED takes over.

If end of file occurs while skipping characters with SKIP-LEADING if it
is non-NIL or while reading the first character otherwise: if EOF-ERROR
is non-NIL (the default), CL:END-OF-FILE is signaled, otherwise
EOF-VALUE and NIL are returned as multiple values.

This function is inlinable, thus allowing callers to declare the type of
STRING."
  (declare (optimize speed)
           (array-length start)) ; Silence SBCL note about assignment to START.
  (let ((end (or end (length string))))
    (declare (array-length end))
    (when (>= start end)
      (return-from read-chars-into-until (values start nil)))
    (cond
      (skip-leading
       (loop for c of-type (or null character) = (read-char stream nil) do
         (cond ((not c)
                (cond (eof-error (error 'end-of-file :stream stream))
                      (t (return-from read-chars-into-until (values eof-value nil)))))
               ((funcall skip-leading c))
               ((funcall pred c) (return-from read-chars-into-until (values start c)))
               (t (setf (char string start) c) (incf start)
                  (when (>= start end)
                    (return-from read-chars-into-until (values start nil)))
                  (return)))))
      (t (let ((c (read-char stream nil)))
           (declare ((or null character) c))
           (cond ((not c)
                  (cond (eof-error (error 'end-of-file :stream stream))
                        (t (return-from read-chars-into-until (values eof-value nil)))))
                 ((funcall pred c) (return-from read-chars-into-until (values start c)))
                 (t (setf (char string start) c) (incf start)
                    (when (>= start end)
                      (return-from read-chars-into-until (values start nil))))))))
    (loop for c of-type (or null character) = (read-char stream nil) do
      (cond ((or (not c) (funcall pred c)) (return (values start c)))
            (t (setf (char string start) c) (incf start)
               (when (>= start end) (return (values start nil))))))))
(declaim (notinline read-chars-into-until))

;;;** Skip characters

(declaim (ftype (function (function
                           stream
                           &key (:eof-error t) (:eof-value t)
                           (:skip-leading (or null function)))
                          (values t &optional))
                skip-chars-until))
(declaim (inline skip-chars-until))
(defun skip-chars-until (pred stream &key (eof-error t) eof-value skip-leading)
  "Skip characters from STREAM until PRED returns non-NIL.
PRED is called on each character read.
Return the character matched by PRED (or NIL if end of file occurred
after skipping at least one meaningful character).

If the SKIP-LEADING predicate is provided, characters matched by it are
skipped until the first non-matching (meaningful) character is
encountered, after which PRED takes over.

If end of file occurs while skipping characters with SKIP-LEADING if it
is non-NIL or while skipping the first character otherwise: if EOF-ERROR
is non-NIL (the default), CL:END-OF-FILE is signaled, otherwise
EOF-VALUE is returned.

This function is inlinable."
  (declare (optimize speed))
  (cond
    (skip-leading
     (loop for c of-type (or null character) = (read-char stream nil) do
       (cond ((not c)
              (cond (eof-error (error 'end-of-file :stream stream))
                    (t (return-from skip-chars-until eof-value))))
             ((funcall skip-leading c))
             ((funcall pred c) (return-from skip-chars-until c))
             (t (return)))))
    (t (let ((c (read-char stream nil)))
         (declare ((or null character) c))
         (cond ((not c)
                (cond (eof-error (error 'end-of-file :stream stream))
                      (t (return-from skip-chars-until eof-value))))
               ((funcall pred c) (return-from skip-chars-until c))))))
  (loop for c of-type (or null character) = (read-char stream nil)
        while (and c (not (funcall pred c)))
        finally (return c)))
(declaim (notinline skip-chars-until))

;;;** Vector helpers

(defmacro dot (x1 y1 z1 x2 y2 z2)
  "Compute the dot product of #(X1 Y1 Z1) and #(X2 Y2 Z2)."
  `(+ (* ,x1 ,x2) (* ,y1 ,y2) (* ,z1 ,z2)))

(defmacro cross (x1 y1 z1 x2 y2 z2)
  "Compute the cross product of #(X1 Y1 Z1) and #(X2 Y2 Z2)."
  (a:once-only (x1 y1 z1 x2 y2 z2)
    `(values (- (* ,y1 ,z2) (* ,z1 ,y2))
             (- (* ,z1 ,x2) (* ,x1 ,z2))
             (- (* ,x1 ,y2) (* ,y1 ,x2)))))

(defmacro norm (x y z)
  "Compute the norm of #(X Y Z)."
  (a:once-only (x y z)
    `(sqrt (dot ,x ,y ,z ,x ,y ,z))))

(defmacro triangle-normal (x1 y1 z1 x2 y2 z2 x3 y3 z3)
  "Compute the norm of triangle #(X1 Y1 Z1), #(X2 Y2 Z2), #(X3 Y3 Z3)."
  (a:once-only (x1 y1 z1 x2 y2 z2 x3 y3 z3)
    (a:with-gensyms (nx ny nz norm)
      `(multiple-value-bind (,nx ,ny ,nz)
           (cross (- ,x2 ,x1) (- ,y2 ,y1) (- ,z2 ,z1)
                  (- ,x3 ,x1) (- ,y3 ,y1) (- ,z3 ,z1))
         (let ((,norm (norm ,nx ,ny ,nz)))
           (unless (zerop ,norm)
             (setf ,nx (/ ,nx ,norm)
                   ,ny (/ ,ny ,norm)
                   ,nz (/ ,nz ,norm)))
           (values ,nx ,ny ,nz))))))

;;;** Mesh helpers

;;; An optimized version of CESOGEN/MESH:MAKE-TRIANGLE-MESH.
(declaim (ftype (function ((vector double-float))
                          (values mesh:triangle-mesh &optional))
                indexate-triangle-mesh))
(defun indexate-triangle-mesh (cells)
  (declare (optimize speed))
  (let ((points-table (make-hash-table :test 'equalp))
        (indexed-cells (make-array (floor (length cells) 3) :element-type 'array-index)))
    (loop for i fixnum below (length indexed-cells) for j fixnum by 3 do
      (let ((p (make-array 3 :element-type 'double-float :initial-contents
                           (locally (declare #+sbcl (sb-ext:muffle-conditions sb-ext:compiler-note))
                             (list (aref cells (+ j 0))
                                   (aref cells (+ j 1))
                                   (aref cells (+ j 2)))))))
        (setf (aref indexed-cells i) (or (gethash p points-table)
                                     (setf (gethash p points-table)
                                           (hash-table-count points-table))))))
    (let ((points (make-array (* 3 (hash-table-count points-table))
                              :element-type 'double-float)))
      (loop for p of-type (simple-array double-float (3))
              being the hash-keys of points-table using (hash-value i)
            for j fixnum = (* 3 i)
            do (setf (aref points (+ j 0)) (aref p 0)
                     (aref points (+ j 1)) (aref p 1)
                     (aref points (+ j 2)) (aref p 2)))
      (make-instance 'mesh:triangle-mesh :points points :cells indexed-cells))))

(defun smallest-index-type (indices)
  "Return the smallest index type that can fit the elements of INDICES."
  (let ((max (reduce #'max indices :initial-value 0)))
    (values
     (cond ((< max (ash 1 8)) '(unsigned-byte 8))
           ((< max (ash 1 16)) '(unsigned-byte 16))
           ((< max (ash 1 32)) '(unsigned-byte 32))
           (t 'a:array-index))
     max)))

;;;** OBJ
;;;
;;; The reference for the OBJ format is Appendix B1 of the Advanced
;;; Visualizer manual:
;;; <http://fegemo.github.io/cefet-cg/attachments/obj-spec.pdf>.
;;;
;;; Appendix B1 mentions the .mod format, which is the binary version of
;;; OBJ, but it is documented nowhere.
;;;
;;; The Sustainability of Digital Formats entry for the OBJ format
;;; contains additional information about the format:
;;; <https://www.loc.gov/preservation/digital/formats/fdd/fdd000507.shtml>.

(declaim (ftype (function (mesh:triangle-mesh (or stream pathname))
                          (values null &optional))
                serialize-obj))
(defun serialize-obj (mesh output)
  "Serialize MESH to OUTPUT in OBJ format."
  (declare (optimize speed))
  (etypecase output
    (stream
     (ensure-character-stream output)
     (let ((points (mesh:points mesh))
           (cells (mesh:cells mesh))
           (*print-pretty* nil)
           (*read-default-float-format* 'double-float))
       (declare ((simple-array double-float (*)) points)
                ((simple-array array-index (*)) cells))
       (loop for j below (length points) by 3 do
         (locally (declare #+sbcl (sb-ext:muffle-conditions sb-ext:compiler-note))
           (write-string "v " output)
           (princ (aref points (+ j 0)) output) (write-char #\Space output)
           (princ (aref points (+ j 1)) output) (write-char #\Space output)
           (princ (aref points (+ j 2)) output) (write-char #\Linefeed output)))
       (loop for i below (length cells) by 3 do
         (write-string "f " output)
         (princ (1+ (aref cells (+ i 0))) output) (write-char #\Space output)
         (princ (1+ (aref cells (+ i 1))) output) (write-char #\Space output)
         (princ (1+ (aref cells (+ i 2))) output) (write-char #\Linefeed output))))
    (pathname
     (uiop:with-output-file (output output :element-type 'character
                                           :if-exists :supersede)
       (serialize-obj mesh output)))))

(declaim (ftype (function ((or stream pathname))
                          (values mesh:triangle-mesh &optional))
                deserialize-obj))
(defun deserialize-obj (input)
  "Deserialize a triangle mesh from INPUT of format OBJ."
  (declare (optimize speed)
           #+sbcl (sb-ext:muffle-conditions sb-ext:code-deletion-note)
           (inline read-chars-into-until skip-chars-until))
  (etypecase input
    (stream
     (ensure-character-stream input)
     (with-standard-io-syntax
       (let ((buffer (make-string 128))
             (unreadp nil)
             (line 1)
             (eol-char nil)
             (crlfp nil)
             (at-eol-p nil)
             (in-comment-p nil)
             (points (make-array 4096 :element-type 'double-float
                                         :adjustable t :fill-pointer 0))
             (cells (make-array 4096 :element-type 'array-index
                                     :adjustable t :fill-pointer 0))
             ;; These for CL:READ-FROM-STRING.
             (*readtable* (copy-readtable))
             (*read-default-float-format* 'double-float)
             (*print-readably* nil)
             (*read-eval* nil))
         (declare (dynamic-extent buffer)
                  (fixnum line))
         (labels ((input-name ()
                    (or (ignore-errors (namestring input)) input))
                  (buffer= (string buffer-end)
                    (string= string buffer :end2 buffer-end))
                  (nbuffer-string (buffer-end)
                    (make-array buffer-end :element-type 'character :displaced-to buffer))
                  (unread (char)
                    (when unreadp
                      (error "~@<Unreading ~S while ~S is in buffer at line ~A of ~S.~:@>"
                             char (char buffer 0) line (input-name)))
                    (setf (char buffer 0) char unreadp t)
                    nil)
                  (raw-eol-p (char)
                    (case char
                      (#.(remove-duplicates '(#\Return #\Linefeed #\Newline)) t)
                      (t nil)))
                  ;; Considers EOL-CHAR, and when CR, consumes next character.
                  (%eolp (char)
                    (cond ((not (raw-eol-p char)) nil)
                          ((null eol-char) t)
                          ((eql char eol-char)
                           (when crlfp
                             (unless (eql (read-char input nil) #\Linefeed)
                               (error "~@<Missing LF in CRLF newline at line ~A of ~S.~:@>"
                                      line (input-name))))
                           t)
                          (t (error "~@<Inconsistent newline ~A at line ~A of ~S.~:@>"
                                    (eol-name char) line (input-name)))))
                  ;; %INLINE-WHITESPACE-P and %WHITESPACEP are meant to
                  ;; be called in a streaming mode, i.e., from
                  ;; READ-CHARS-INTO-UNTIL or SKIP-CHARS-UNTIL.
                  ;;
                  ;; IN-COMMENT-P could be closed over here, but making
                  ;; this an anonymous function increases consing.
                  (%inline-whitespace-p (char)
                    (cond ((or (eql char #\Space) (eql char #\Tab)) t)
                          ((%eolp char) (setf in-comment-p nil) nil)
                          (in-comment-p t)
                          ((eql char #\#) (setf in-comment-p t) t)
                          (t nil)))
                  ;; %WHITESPACEP is an inlined %INLINE-WHITESPACE-P,
                  ;; adjusted to accept newlines, to be more efficient.
                  ;; It also increments LINE.
                  ;; Normally %INLINE-WHITESPACE-P is followed by calls
                  ;; to %WHITESPACEP, so the line cannot be incremented
                  ;; there.
                  ;; IN-COMMENT-P cannot be closed over here, because this
                  ;; function is invoked just once in PARSE.
                  (%whitespacep (char)
                    (cond ((or (eql char #\Space) (eql char #\Tab)) t)
                          ((%eolp char) (incf line) (setf in-comment-p nil) t)
                          (in-comment-p t)
                          ((eql char #\#) (setf in-comment-p t) t)
                          (t nil)))
                  ;; Set EOL-CHAR and return non-NIL if CHAR is CR and the
                  ;; next char is not whitespace.
                  ;; If UNREAD is non-NIL, unread the next char if necessary.
                  ;; If UNREAD is NIL, return it instead.
                  (eol/not-whitespace-p (char &key (unread t))
                    (setf eol-char char)
                    (if (not (eql eol-char #\Return)) nil
                        (let ((char (read-char input nil)))
                          (cond
                            ((null char) nil)
                            ((eql char #\Linefeed) (setf crlfp t) nil)
                            ;; This may set IN-COMMENT-P.
                            ((%whitespacep char) nil)
                            (unread (unread char) t)
                            (t char)))))
                  ;; Advances only in line.
                  (parse (pred &optional what)
                    (let ((pos nil)
                          (next-char nil))
                      (cond
                        (at-eol-p (setf pos 0))
                        (t
                         (multiple-value-setq (pos next-char)
                           (read-chars-into-until
                            #'%whitespacep buffer input
                            :eof-error nil
                            :start (if unreadp 1 0)
                            :skip-leading (if unreadp nil #'%inline-whitespace-p)))
                         (when unreadp
                           (setf unreadp nil)
                           (when (null pos)
                             (setf pos 1)))
                         (setf next-char (cond ((not (null eol-char))
                                                (when (eql next-char eol-char)
                                                  (setf at-eol-p t)
                                                  (decf line))
                                                nil)
                                               ;; EOL immediately following data.
                                               ((raw-eol-p next-char)
                                                (setf at-eol-p t)
                                                (decf line)
                                                (eol/not-whitespace-p next-char :unread nil))
                                               (t nil)))))
                      (cond ((null pos)
                             (error "~@<Expected ~A at end of file ~S.~:@>"
                                    what (input-name)))
                            ((zerop pos)
                             (error "~@<Expected ~A at end of line ~A in ~S.~:@>"
                                    what line (input-name)))
                            ((>= pos (length buffer))
                             (error "~@<Word ~S is too long for the internal buffer ~
                                        at line ~A of ~S.~:@>"
                                    (concatenate 'string (nbuffer-string 32) "...")
                                    line (input-name))))
                      (locally (declare #+sbcl (sb-ext:muffle-conditions sb-ext:compiler-note))
                        (let ((result (funcall pred pos)))
                          (when (null result)
                            (error "~@<Expected ~A, got ~S at line ~A of ~S.~:@>"
                                   what (nbuffer-string pos) line (input-name)))
                          (unless (null next-char)
                            (unread next-char))
                          result))))
                  (more-inline-data-p ()
                    (not (or at-eol-p
                             (null (skip-chars-until
                                    (lambda (char)
                                      (cond ((%inline-whitespace-p char) nil)
                                            ((raw-eol-p char)
                                             (setf at-eol-p t)
                                             (when (null eol-char)
                                               (eol/not-whitespace-p char))
                                             t)
                                            (t (unread char) t)))
                                    input :eof-error nil)))))
                  ;; Skip trailing data, blank lines and comment lines.
                  (skip-trailing ()
                    ;; Comments end at EOL, so they are guaranteed to be done after this.
                    (setf in-comment-p nil)
                    (cond
                      (at-eol-p (setf at-eol-p nil))
                      ;; Trailing data or comments in line.
                      ((null (skip-chars-until (lambda (char)
                                                 (cond ((%eolp char)
                                                        (when (null eol-char)
                                                          (eol/not-whitespace-p char))
                                                        t)
                                                       (t nil)))
                                               input :eof-error nil))
                       (return-from skip-trailing nil)))
                    (incf line)
                    (when unreadp
                      (return-from skip-trailing (char buffer 0)))
                    (skip-chars-until (lambda (char)
                                        (cond ((%whitespacep char) nil)
                                              (t (unread char) t)))
                                      input :eof-error nil))
                  ;; Could also be named REAL, since complex types are not
                  ;; relevant here, but “expected scalar at…” sounds better.
                  (scalar ()
                    (parse
                     (lambda (pos)
                       (locally (declare #+sbcl (sb-ext:muffle-conditions sb-ext:compiler-note))
                         (ignore-errors (float (read-from-string buffer nil nil :end pos) 1d0))))
                     "scalar"))
                  (index ()
                    (let ((index (parse
                                  (lambda (pos)
                                    (let ((slash (position #\/ buffer :end pos)))
                                      (ignore-errors (parse-integer buffer :end (or slash pos)))))
                                  "index")))
                      ;; Leave NULL in the declaration lest SBCL complain incorrectly.
                      (declare ((or null fixnum) index))
                      (cond ((minusp index)
                             (+ (floor (length points) 3) index))
                            ((plusp index)
                             (decf index)
                             (when (>= (* 3 index) (length points))
                               (error "~@<Point index ~A (one-based ~A) is out of bounds ~
                                          of ~A point~:P at line ~A of ~S.~:@>"
                                      index (1+ index) (floor (length points) 3)
                                      line (input-name)))
                             index)
                            (t (error "~@<Expected nonzero one-based index at line ~A of ~S.~:@>"
                                      line (input-name)))))))
           (declare (inline raw-eol-p %inline-whitespace-p %whitespacep
                            parse skip-trailing))
           ;; Skip blank and comment lines.
           (loop until (or unreadp (null (skip-chars-until
                                          (lambda (char)
                                            (cond ((not (%whitespacep char))
                                                   (unread char) t)
                                                  ((raw-eol-p char)
                                                   (when (null eol-char)
                                                     (eol/not-whitespace-p char))
                                                   nil)
                                                  (t nil)))
                                          input :eof-error nil))))
           (when unreadp
             (loop
               (parse (lambda (pos)
                        (cond ((buffer= "v" pos)
                               (vector-push-extend (scalar) points)
                               (vector-push-extend (scalar) points)
                               (vector-push-extend (scalar) points))
                              ((buffer= "f" pos)
                               (let ((a (index)))
                                 (when (more-inline-data-p)
                                   (let ((b (index)))
                                     (when (more-inline-data-p)
                                       (let ((c (index)))
                                         (unless (more-inline-data-p)
                                           (vector-push-extend a cells)
                                           (vector-push-extend b cells)
                                           (vector-push-extend c cells)))))))))
                        ;; Way too many line types, unlike PLY, so skip unrecognized ones.
                        t)
                      "keyword")
               (when (null (skip-trailing))
                 (return))))
           (make-instance 'mesh:triangle-mesh :points (copy-seq points)
                                              :cells (copy-seq cells))))))
    (pathname
     (uiop:with-input-file (input input :element-type 'character)
       (deserialize-obj input)))))

;;; Benchmarking
#+(or)
(let ((file #p"/tmp/gyroid.obj"))
  (uiop:with-output-file (stream file :if-exists nil :element-type 'character)
    (when stream
      (format t "Generating gyroid.~%")
      (cesogen:serialize
       (cesogen:contour (mesh:make-uniform-mesh #(-1 -1 -1 1 1 1) :dimensions #(150 150 150))
                        #'cesogen/tpms:gyroid)
       stream)))
  (time (deserialize file)))
#+(or) (delete-file #p"/tmp/gyroid.obj")

;;;** OFF
;;;
;;; The reference for the OFF format is the manual of Geomview, for which
;;; OFF was developed: <http://geomview.org/docs/html/OFF.html>.
;;;
;;; Binary OFF is rarer than text OFF — binary OFF is unsupported by F3D
;;; and meshio, for example — so the default format will be text.

(declaim (ftype (function (mesh:triangle-mesh
                           (or stream pathname)
                           &key (:format (member :binary :text)))
                          (values null &optional))
                serialize-off))
(defun serialize-off (mesh output &key (format :text))
  "Serialize MESH to OUTPUT in OFF format.
FORMAT can be :BINARY for binary OFF or :TEXT (the default) for
text (ASCII) OFF."
  (declare (optimize speed))
  (etypecase output
    (stream
     (let ((points (mesh:points mesh))
           (cells (mesh:cells mesh))
           (*print-pretty* nil))
       (declare ((simple-array double-float (*)) points)
                ((simple-array array-index (*)) cells))
       (ecase format
         (:binary
          (ensure-binary-stream output)
          (multiple-value-bind (type index) (smallest-index-type cells)
            (unless (subtypep type '(unsigned-byte 32))
              (error "Index ~A exceeds binary OFF limit of 32 bits." index)))
          (write-sequence #.(map 'vector #'char-code
                                 (format nil "OFF BINARY~C" #\Linefeed))
                          output)
          (nibbles:write-ub32/be (floor (length points) 3) output)
          (nibbles:write-ub32/be (floor (length cells) 3) output)
          (nibbles:write-ub32/be 0 output) ; Edges
          (loop for j below (length points) do
            (nibbles:write-ieee-single/be (float (aref points j) 1f0) output))
          (loop for i below (length cells) by 3 do
            (nibbles:write-ub32/be 3 output)
            (nibbles:write-ub32/be-sequence cells output :start i :end (+ i 3))
            (nibbles:write-ub32/be 0 output))) ; Colors
         (:text
          (ensure-character-stream output)
          (let ((*read-default-float-format* 'double-float))
            (write-string #.(format nil "OFF~C" #\Linefeed) output)
            (princ (floor (length points) 3) output)
            (write-char #\Space output)
            (princ (floor (length cells) 3) output)
            (write-string #.(format nil " 0~C" #\Linefeed) output) ; Edges
            (loop for j below (length points) by 3 do
              (locally (declare #+sbcl (sb-ext:muffle-conditions sb-ext:compiler-note))
                (princ (aref points (+ j 0)) output) (write-char #\Space output)
                (princ (aref points (+ j 1)) output) (write-char #\Space output)
                (princ (aref points (+ j 2)) output) (write-char #\Linefeed output)))
            (loop for i below (length cells) by 3 do
              (write-string "3 " output)
              (princ (aref cells (+ i 0)) output) (write-char #\Space output)
              (princ (aref cells (+ i 1)) output) (write-char #\Space output)
              (princ (aref cells (+ i 2)) output) (write-char #\Linefeed output)))))))
    (pathname
     (ecase format
       (:binary
        (uiop:with-output-file (output output :element-type '(unsigned-byte 8)
                                              :if-exists :supersede)
          (serialize-off mesh output :format format)))
       (:text
        (uiop:with-output-file (output output :element-type 'character
                                              :if-exists :supersede)
          (serialize-off mesh output :format format)))))))

;;; TODO: Catch EOF from byte-reading functions to provide better error
;;; messages.
(declaim (ftype (function ((or stream pathname))
                          (values mesh:triangle-mesh &optional))
                deserialize-off))
(defun deserialize-off (input)
  "Deserialize a triangle mesh from INPUT of format OFF."
  (declare (optimize speed)
           #+sbcl (sb-ext:muffle-conditions sb-ext:code-deletion-note)
           (inline read-chars-into-until skip-chars-until))
  (etypecase input
    (stream
     (ensure-character-stream input)
     (with-standard-io-syntax
       (let ((buffer (make-string 128))
             (unreadp nil)
             (line 1)
             (eol-char nil)
             (crlfp nil)
             (at-eol-p nil)
             (in-comment-p nil)
             (binaryp nil)
             (num-points 0)
             (num-polys 0)
             ;; These for CL:READ-FROM-STRING.
             (*readtable* (copy-readtable))
             (*read-default-float-format* 'double-float)
             (*print-readably* nil)
             (*read-eval* nil))
         (declare (dynamic-extent buffer)
                  (fixnum line num-points num-polys))
         (labels ((input-name ()
                    (or (ignore-errors (namestring input)) input))
                  (buffer= (string buffer-end)
                    (string= string buffer :end2 buffer-end))
                  (nbuffer-string (buffer-end)
                    (make-array buffer-end :element-type 'character :displaced-to buffer))
                  (unread (char)
                    (when unreadp
                      (error "~@<Unreading ~S while ~S is in buffer at line ~A of ~S.~:@>"
                             char (char buffer 0) line (input-name)))
                    (setf (char buffer 0) char unreadp t)
                    nil)
                  (raw-eol-p (char)
                    (case char
                      (#.(remove-duplicates '(#\Return #\Linefeed #\Newline)) t)
                      (t nil)))
                  ;; Considers EOL-CHAR, and when CR, consumes next character.
                  (%eolp (char)
                    (cond ((not (raw-eol-p char)) nil)
                          ((null eol-char) t)
                          ((eql char eol-char)
                           (when crlfp
                             (unless (eql (read-char input nil) #\Linefeed)
                               (error "~@<Missing LF in CRLF newline at line ~A of ~S.~:@>"
                                      line (input-name))))
                           t)
                          (t (error "~@<Inconsistent newline ~A at line ~A of ~S.~:@>"
                                    (eol-name char) line (input-name)))))
                  ;; %INLINE-WHITESPACE-P and %WHITESPACEP are meant to
                  ;; be called in a streaming mode, i.e., from
                  ;; READ-CHARS-INTO-UNTIL or SKIP-CHARS-UNTIL.
                  ;;
                  ;; IN-COMMENT-P could be closed over here, but making
                  ;; this an anonymous function increases consing.
                  (%inline-whitespace-p (char)
                    (cond ((or (eql char #\Space) (eql char #\Tab)) t)
                          ((%eolp char) (setf in-comment-p nil) nil)
                          (in-comment-p t)
                          ((eql char #\#) (setf in-comment-p t) t)
                          (t nil)))
                  ;; %WHITESPACEP is an inlined %INLINE-WHITESPACE-P,
                  ;; adjusted to accept newlines, to be more efficient.
                  ;; It also increments LINE.
                  ;; Normally %INLINE-WHITESPACE-P is followed by calls
                  ;; to %WHITESPACEP, so the line cannot be incremented
                  ;; there.
                  ;; IN-COMMENT-P cannot be closed over here, because this
                  ;; function is invoked just once in PARSE.
                  (%whitespacep (char)
                    (cond ((or (eql char #\Space) (eql char #\Tab)) t)
                          ((%eolp char) (incf line) (setf in-comment-p nil) t)
                          (in-comment-p t)
                          ((eql char #\#) (setf in-comment-p t) t)
                          (t nil)))
                  ;; Set EOL-CHAR and return NIL.
                  ;;
                  ;; Detecting CR line endings in OFF is impossible when
                  ;; only one line precedes the binary data, which is
                  ;; the usual situation, so forbid them.
                  ;;
                  ;; The API is kept the same as in the other deserializers
                  ;; even though it could be simplified.
                  (eol/not-whitespace-p (char &key (unread t))
                    (declare (ignore unread))
                    (setf eol-char char)
                    (when (eql eol-char #\Return)
                      (unless (eql (read-char input nil) #\Linefeed)
                        (error "~@<Missing LF in CRLF newline at line ~A of ~S.~:@>"
                               line (input-name)))
                      (setf crlfp t))
                    nil)
                  ;; Advances only in line.
                  (parse (pred &optional what)
                    (let ((pos nil)
                          (next-char nil))
                      (cond
                        (at-eol-p (setf pos 0))
                        (t
                         (multiple-value-setq (pos next-char)
                           (read-chars-into-until
                            #'%whitespacep buffer input
                            :eof-error nil
                            :start (if unreadp 1 0)
                            :skip-leading (if unreadp nil #'%inline-whitespace-p)))
                         (when unreadp
                           (setf unreadp nil)
                           (when (null pos)
                             (setf pos 1)))
                         (setf next-char (cond ((not (null eol-char))
                                                (when (eql next-char eol-char)
                                                  (setf at-eol-p t)
                                                  (decf line))
                                                nil)
                                               ;; EOL immediately following data.
                                               ((raw-eol-p next-char)
                                                (setf at-eol-p t)
                                                (decf line)
                                                (eol/not-whitespace-p next-char :unread nil))
                                               (t nil)))))
                      (cond ((null pos)
                             (error "~@<Expected ~A at end of file ~S.~:@>"
                                    (etypecase pred
                                      (string (or what (prin1-to-string pred)))
                                      (function what))
                                    (input-name)))
                            ((zerop pos)
                             (error "~@<Expected ~A at end of line ~A in ~S.~:@>"
                                    (etypecase pred
                                      (string (or what (prin1-to-string pred)))
                                      (function what))
                                    line (input-name)))
                            ((>= pos (length buffer))
                             (error "~@<Word ~S is too long for the internal buffer ~
                                        at line ~A of ~S.~:@>"
                                    (concatenate 'string (nbuffer-string 32) "...")
                                    line (input-name))))
                      (locally (declare #+sbcl (sb-ext:muffle-conditions sb-ext:compiler-note))
                        (prog1 (etypecase pred
                                 (string
                                  (unless (buffer= pred pos)
                                    (error "~@<Expected ~A, got ~S at line ~A of ~S.~:@>"
                                           (or what (prin1-to-string pred))
                                           (nbuffer-string pos) line (input-name)))
                                  t)
                                 (function
                                  (let ((result (funcall pred pos)))
                                    (when (null result)
                                      (error "~@<Expected ~A, got ~S at line ~A of ~S.~:@>"
                                             what (nbuffer-string pos) line (input-name)))
                                    result)))
                          (unless (null next-char)
                            (unread next-char))))))
                  (more-inline-data-p ()
                    (not (or at-eol-p
                             (null (skip-chars-until
                                    (lambda (char)
                                      (cond ((%inline-whitespace-p char) nil)
                                            ((raw-eol-p char)
                                             (setf at-eol-p t)
                                             (when (null eol-char)
                                               (eol/not-whitespace-p char))
                                             t)
                                            (t (unread char) t)))
                                    input :eof-error nil)))))
                  (skip-to-eol ()
                    ;; Comments end at EOL, so they are definitely done after this.
                    (setf in-comment-p nil)
                    (cond
                      (at-eol-p (setf at-eol-p nil))
                      ;; Trailing data or comments in line.
                      ((null (skip-chars-until (lambda (char)
                                                 (cond ((%eolp char)
                                                        (when (null eol-char)
                                                          (eol/not-whitespace-p char))
                                                        t)
                                                       (t nil)))
                                               input :eof-error nil))
                       (return-from skip-to-eol nil)))
                    (incf line))
                  ;; Skip trailing data, blank lines and comment lines.
                  (skip-trailing ()
                    (skip-to-eol)
                    (when unreadp
                      (return-from skip-trailing (char buffer 0)))
                    (skip-chars-until (lambda (char)
                                        (cond ((%whitespacep char) nil)
                                              (t (unread char) t)))
                                      input :eof-error nil))
                  (word ()
                    (parse (lambda (pos)
                             (locally (declare #+sbcl (sb-ext:muffle-conditions sb-ext:compiler-note))
                               (make-array pos :element-type 'character
                                               :initial-contents (nbuffer-string pos))))
                           "word"))
                  ;; Named TALLY so no need to shadow CL:COUNT.
                  (tally/binary ()
                    (nibbles:read-ub32/be input))
                  (tally/text (&optional (what "count"))
                    (parse (lambda (pos) (ignore-errors (parse-integer buffer :end pos)))
                           what))
                  ;; Could also be named REAL, since complex types are not
                  ;; relevant here, but “expected scalar at…” sounds better.
                  (scalar/binary ()
                    (locally (declare #+sbcl (sb-ext:muffle-conditions sb-ext:compiler-note))
                      (float (nibbles:read-ieee-single/be input) 1d0)))
                  (scalar/text ()
                    (parse
                     (lambda (pos)
                       (locally (declare #+sbcl (sb-ext:muffle-conditions sb-ext:compiler-note))
                         (ignore-errors (float (read-from-string buffer nil nil :end pos) 1d0))))
                     "scalar"))
                  (index/binary ()
                    (let ((index (nibbles:read-ub32/be input)))
                      (when (>= index num-points)
                        ;; TODO Track offsets here and elsewhere?
                        (error "~@<Point index ~A is out of bounds of ~A point~:P in ~S.~:@>"
                               index num-points (input-name)))
                      index))
                  (index/text ()
                    (let ((index (parse
                                  (lambda (pos)
                                    (ignore-errors (parse-integer buffer :end pos)))
                                  "index")))
                      ;; Leave NULL in the declaration lest SBCL complain incorrectly.
                      (declare ((or null fixnum) index))
                      (when (or (minusp index) (>= index num-points))
                        (error "~@<Point index ~A is out of bounds ~
                                   of ~A point~:P at line ~A of ~S.~:@>"
                               index num-points line (input-name)))
                      index)))
           (declare (inline raw-eol-p %inline-whitespace-p %whitespacep
                            parse skip-to-eol skip-trailing))
           ;; Skip blank and comment lines.
           (loop until (or unreadp (null (skip-chars-until
                                          (lambda (char)
                                            (cond ((not (%whitespacep char))
                                                   (unread char) t)
                                                  ((raw-eol-p char)
                                                   (when (null eol-char)
                                                     (eol/not-whitespace-p char))
                                                   nil)
                                                  (t nil)))
                                          input :eof-error nil))))
           (let ((texturesp nil)
                 (colorsp nil)
                 (normalsp nil)
                 (w-component-p nil)
                 (componentsp nil))
             (let ((word (word)))
               (cond
                 ((a:ends-with-subseq "OFF" word)
                  (let ((start 0))
                    (declare (array-length start))
                    (when (a:starts-with-subseq "ST" word :start2 start)
                      (incf start 2) (setf texturesp t))
                    (when (a:starts-with-subseq "C" word :start2 start)
                      (incf start 1) (setf colorsp t))
                    (when (a:starts-with-subseq "N" word :start2 start)
                      (incf start 1) (setf normalsp t))
                    (when (a:starts-with-subseq "4" word :start2 start)
                      (incf start 1) (setf w-component-p t))
                    (when (a:starts-with-subseq "n" word :start2 start)
                      (incf start 1) (setf componentsp t))
                    (unless (string= "OFF" word :start2 start)
                      (error "~@<~S format is unrecognized.~:@>" word))
                    ;; Parse fails without UNREADP.
                    (when (and (more-inline-data-p) unreadp)
                      (parse (lambda (pos)
                               (when (buffer= "BINARY" pos)
                                 (setf binaryp t))
                               t)
                             "\"BINARY\""))
                    (cond
                      (binaryp
                       (skip-to-eol)
                       (assert (null unreadp))
                       (ensure-bivalent-binary-stream input)
                       (when componentsp
                         (let ((num-components (tally/binary)))
                           (unless (eql num-components 3)
                             (error "~@<Expected component count of 3, got ~A in ~S~:@>"
                                    num-components (input-name)))))
                       (setf num-points (tally/binary)
                             num-polys (tally/binary))
                       (tally/binary))  ; Edges
                      (t
                       (skip-trailing)
                       (when componentsp
                         (let ((num-components (tally/text "component count")))
                           (unless (eql num-components 3)
                             (error "~@<Expected component count of 3, got ~A at line ~A of ~S~:@>"
                                    num-components line (input-name))))
                         (skip-trailing))
                       (setf num-points (tally/text "point count")
                             num-polys (tally/text "polygon count"))
                       (skip-trailing))))) ; Edges
                 (t
                  (let ((num-components (ignore-errors (parse-integer word))))
                    (cond
                      ((null num-components)
                       (error "~@<Expected \"OFF\", got ~S at line ~A of ~S.~:@>"
                              word line (input-name)))
                      ((null (more-inline-data-p))
                       (unless (eql num-components 3)
                         (error "~@<Expected component count of 3, got ~A at line ~A of ~S~:@>"
                                num-components line (input-name)))
                       (skip-trailing)
                       (setf num-points (tally/text "point count")))
                      (t (rotatef num-points num-components))))
                  (setf num-polys (tally/text "polygon count"))
                  (skip-trailing)))) ; Edges
             (funcall
              (compile
               nil
               `(lambda ()
                  (declare #+sbcl (sb-ext:muffle-conditions sb-ext:code-deletion-note))
                  (let ((points (make-array ,(the array-length (* 3 num-points))
                                            :element-type 'double-float))
                        (cells (make-array ,(the array-length (* 3 num-polys))
                                           :element-type 'array-index)))
                    ,(flet ((tally (&optional what)
                              (if binaryp `(funcall ,#'tally/binary)
                                  `(funcall ,#'tally/text ,what))))
                       (multiple-value-bind (scalar index)
                           (if binaryp
                               (values `(funcall ,#'scalar/binary) `(funcall ,#'index/binary))
                               (values `(funcall ,#'scalar/text) `(funcall ,#'index/text)))
                         `(let (,@(if (not binaryp) '()
                                      `((discard (make-array
                                                  ,(max (* 4 (max (+ (if w-component-p 1 0)
                                                                     (if normalsp 3 0)
                                                                     (if colorsp 4 0)
                                                                     (if texturesp 2 0))
                                                                  1))) ; for polygons
                                                  :element-type '(unsigned-byte 8))))))
                            ,@(if (not binaryp) '()
                                  `((declare (dynamic-extent discard))))
                            (loop with j fixnum = 0 repeat ,num-points
                                  do (setf (aref points j) ,scalar) (incf j)
                                     (setf (aref points j) ,scalar) (incf j)
                                     (setf (aref points j) ,scalar) (incf j)
                                  ,@(cond (binaryp
                                           (if (or w-component-p normalsp colorsp texturesp)
                                               `((read-sequence discard ,input))
                                               '()))
                                          (t `((funcall ,#'skip-trailing)))))
                            (loop with i fixnum = 0 repeat ,num-polys
                                  do (let ((num-indices ,(tally "index count")))
                                       (cond ((eql num-indices 3)
                                              (setf (aref cells i) ,index) (incf i)
                                              (setf (aref cells i) ,index) (incf i)
                                              (setf (aref cells i) ,index) (incf i))
                                             ,@(if (not binaryp) '()
                                                   `((t (loop repeat num-indices
                                                              do (read-sequence
                                                                  discard ,input :end 4))))))
                                       ,(cond (binaryp
                                               `(loop repeat ,(tally "color count")
                                                      do (read-sequence discard ,input :end 4)))
                                              (t `(funcall ,#'skip-trailing))))
                                  finally (unless (eql i (length cells))
                                            (setf cells (subseq cells 0 i)))))))
                    (make-instance 'mesh:triangle-mesh :points points :cells cells))))))))))
    (pathname
     (uiop:with-input-file (input input) ; Bivalent on SBCL
       (deserialize-off input)))))

;;;** PLY

;;; Some resources describing the format:
;;;
;;; - Sustainability of Digital Formats entry for the PLY format:
;;;   <https://www.loc.gov/preservation/digital/formats/fdd/fdd000501.shtml>
;;; - Grek Turk's description of the PLY format:
;;;   <https://web.archive.org/web/20161204152348/http://www.dcs.ed.ac.uk/teaching/cs4/www/graphics/Web/ply.html>
;;; - Another description by Greg Turk of the PLY format, with some extensions:
;;;   <http://gamma.cs.unc.edu/POWERPLANT/papers/ply.pdf>
;;; - Another description by Greg Turk of the PLY format, with explicit-width types:
;;;   <https://people.math.sc.edu/Burkardt/data/ply/ply.txt>
;;; - Wikipedia entry for the PLY format:
;;;   <https://en.wikipedia.org/wiki/PLY_(file_format)>

;;; So apparently the spec says CR, but nobody does that.
;;; So just accept any line separator, but write newlines.
;;;
;;; See <https://projects.blender.org/blender/blender-addons/issues/78278#issuecomment-26481>.

;;; FIXME Possibly cast to single-float even in STL text.

;;; May not use all these types, remove unused?
;;; TODO Better name for these tables?
;;;
;;; The 64-bit types are not officially supported, but meshio is able to
;;; read files with int64 and uint64 types, though when writing it
;;; currently casts int64 types to int32 but accidentally writes uint64
;;; as is.
;;;
;;; Prefer the fixed-width names because meshio fails with ushort but
;;; succeeds with uint16.
;;; Though it is moot since F3D and PyVista fail with either, thus we
;;; cannot use index sizes other than 32 bits.
(defparameter *ply-to-lisp-types*
  `(("char" . (signed-byte 8))
    ("uchar" . (unsigned-byte 8))
    ("short" . (signed-byte 16))
    ("ushort" . (unsigned-byte 16))
    ("int" . (signed-byte 32))
    ("uint" . (unsigned-byte 32))
    ("long" . (signed-byte 64))
    ("ulong" . (unsigned-byte 64))
    ("float" . single-float)
    ("double" . double-float)
    ("int8" . (signed-byte 8))
    ("uint8" . (unsigned-byte 8))
    ("int16" . (signed-byte 16))
    ("uint16" . (unsigned-byte 16))
    ("int32" . (signed-byte 32))
    ("uint32" . (unsigned-byte 32))
    ("int64" . (integer ,(- (1- array-dimension-limit))
                        (,(1- array-dimension-limit))))
    ("uint64" . a:array-index)
    ("float32" . single-float)
    ("float64" . double-float)))

(defparameter *lisp-to-ply-types*
  `(((unsigned-byte 8) . "uint8")
    ((unsigned-byte 16) . "uint16")
    ((unsigned-byte 32) . "uint32")
    (a:array-index . "uint64")
    (single-float . "float32")
    (double-float . "float64")))

(defun ply-to-lisp-type (type)
  (cdr (assoc type *ply-to-lisp-types* :test #'equal)))

(defun lisp-to-ply-type (type)
  (cdr (assoc type *lisp-to-ply-types* :test #'equal)))

(declaim (ftype (function (mesh:triangle-mesh
                           (or stream pathname)
                           &key (:format (member :binary :text)))
                          (values null &optional))
                serialize-ply))
(defun serialize-ply (mesh output &key (format :binary))
  "Serialize MESH to OUTPUT in PLY format.
FORMAT can be :BINARY (the default) for binary PLY or :TEXT for
text (ASCII) PLY."
  (declare (optimize speed))
  (etypecase output
    (stream
     (let ((points (mesh:points mesh))
           (cells (mesh:cells mesh))
           (*print-pretty* nil))
       (declare ((simple-array double-float (*)) points)
                ((simple-array array-index (*)) cells))
       (multiple-value-bind (type index) (smallest-index-type cells)
         (unless (subtypep type '(unsigned-byte 32))
           (error "Index ~A exceeds PLY limit of 32 bits." index)))
       (ecase format
         (:binary
          (ensure-binary-stream output)
          (macrolet ((write-sequence* (string stream)
                       `(write-sequence
                         ,(if (constantp string)
                              (map 'vector #'char-code string)
                              `(map 'vector #'char-code ,string))
                         ,stream))
                     (write-byte* (char stream)
                       `(write-byte
                         ,(if (constantp char)
                              (char-code char)
                              `(char-code ,char))
                         ,stream)))
            (write-sequence* #.(format nil "ply~C~
                                            format binary_little_endian 1.0~C~
                                            element vertex "
                                       #\Linefeed #\Linefeed)
                             output)
            (write-sequence* (princ-to-string (floor (length points) 3)) output)
            (write-sequence* #.(format nil "~C~
                                            property double x~C~
                                            property double y~C~
                                            property double z~C~
                                            element face "
                                     #\Linefeed #\Linefeed #\Linefeed #\Linefeed)
                             output)
            (write-sequence* (princ-to-string (floor (length cells) 3)) output)
            (write-sequence* #.(format nil "~C~
                                            property list uchar uint vertex_indices~C~
                                            end_header~C"
                                     #\Linefeed #\Linefeed #\Linefeed)
                             output))
          (loop for j below (length points) do
            (locally (declare #+sbcl (sb-ext:muffle-conditions sb-ext:compiler-note))
              (nibbles:write-ieee-double/le (aref points j) output)))
          (loop for i below (length cells) by 3 do
            (write-byte 3 output)
            (nibbles:write-ub32/le-sequence cells output :start i :end (+ i 3))))
         (:text
          (ensure-character-stream output)
          (let ((*read-default-float-format* 'double-float))
            (write-string #.(format nil "ply~C~
                                         format ascii 1.0~C~
                                         element vertex "
                                    #\Linefeed #\Linefeed)
                          output)
            (princ (floor (length points) 3) output)
            (write-string #.(format nil "~C~
                                         property double x~C~
                                         property double y~C~
                                         property double z~C~
                                         element face "
                                    #\Linefeed #\Linefeed #\Linefeed #\Linefeed)
                          output)
            (princ (floor (length cells) 3) output)
            (write-string #.(format nil "~C~
                                         property list uchar uint vertex_indices~C~
                                         end_header~C"
                                    #\Linefeed #\Linefeed #\Linefeed)
                          output)
            (loop for j below (length points) by 3 do
              (locally (declare #+sbcl (sb-ext:muffle-conditions sb-ext:compiler-note))
                (princ (aref points (+ j 0)) output) (write-char #\Space output)
                (princ (aref points (+ j 1)) output) (write-char #\Space output)
                (princ (aref points (+ j 2)) output) (write-char #\Linefeed output)))
            (loop for i below (length cells) by 3 do
              (write-string "3 " output)
              (princ (aref cells (+ i 0)) output) (write-char #\Space output)
              (princ (aref cells (+ i 1)) output) (write-char #\Space output)
              (princ (aref cells (+ i 2)) output) (write-char #\Linefeed output)))))))
    (pathname
     (ecase format
       (:binary
        (uiop:with-output-file (output output :element-type '(unsigned-byte 8)
                                              :if-exists :supersede)
          (serialize-ply mesh output :format format)))
       (:text
        (uiop:with-output-file (output output :element-type 'character
                                              :if-exists :supersede)
          (serialize-ply mesh output :format format)))))))

;;; FIXME Why is read-byte for sb8 the same as read-byte for ub8?
(defun binary-reader (type byte-order)
  (handler-case
      (ecase byte-order
        (:little-endian
         (case type
           (single-float #'nibbles:read-ieee-single/le)
           (double-float #'nibbles:read-ieee-double/le)
           (t (destructuring-bind (base-type bit-size) type
                (ecase base-type
                  (signed-byte
                   (ecase bit-size
                     (8 #'read-byte)
                     (16 #'nibbles:read-sb16/le)
                     (32 #'nibbles:read-sb32/le)
                     (64 #'nibbles:read-sb64/le)))
                  (unsigned-byte
                   (ecase bit-size
                     (8 #'read-byte)
                     (16 #'nibbles:read-ub16/le)
                     (32 #'nibbles:read-ub32/le)
                     (64 #'nibbles:read-ub64/le))))))))
        (:big-endian
         (case type
           (single-float #'nibbles:read-ieee-single/be)
           (double-float #'nibbles:read-ieee-double/be)
           (t (destructuring-bind (base-type bit-size) type
                (ecase base-type
                  (signed-byte
                   (ecase bit-size
                     (8 #'read-byte)
                     (16 #'nibbles:read-sb16/be)
                     (32 #'nibbles:read-sb32/be)
                     (64 #'nibbles:read-sb64/be)))
                  (unsigned-byte
                   (ecase bit-size
                     (8 #'read-byte)
                     (16 #'nibbles:read-ub16/be)
                     (32 #'nibbles:read-ub32/be)
                     (64 #'nibbles:read-ub64/be)))))))))
    (error ()
      (error "No reader known for ~S of byte order ~S." type byte-order))))

;;; Section 7.3.8.1 of the PDF spec
;;; <https://opensource.adobe.com/dc-acrobat-sdk-docs/pdfstandards/PDF32000_2008.pdf>
;;; says that stream objects are delimited by 'stream' and 'endstream', and that
;;; after the 'stream', it must be either LF or CRLF, but not just CR, because otherwise
;;; it's impossible to tell.
;;; So that's what I'd have to do here.
;;;
;;; Hah pcl accepts only one format for line endings.
;;; That could be a good way to calculate the line numbers.
;;; But it requires keeping track of the first line ending.
;;; Unless I compile a function at the beginning with the appropriate line ending.
;;; Aha, and Blender also does this.
;;;
;;; I guess setting aside PDF spec:
;;; would I be able to support more file formats by accepting all CR or all CRLF or all LF,
;;; or by accepting random variations of those, which effectively add up
;;; to accepting CRLF and LF, since the files with binary require an LF.
;;;
;;; Ok, no, I have to enforce the same line ending type.
;;; Blender did it in response to apparently a Rhinos3D file format that did presumably
;;; only CR.
(declaim (ftype (function ((or stream pathname))
                          (values mesh:triangle-mesh &optional))
                deserialize-ply))
(defun deserialize-ply (input)
  "Deserialize a triangle mesh from INPUT of format PLY."
  (declare (optimize speed)
           #+sbcl (sb-ext:muffle-conditions sb-ext:code-deletion-note)
           (inline read-chars-into-until skip-chars-until))
  (etypecase input
    (stream
     (ensure-character-stream input)
     (with-standard-io-syntax
       (let ((buffer (make-string 128))
             (unreadp nil)
             (line 1)
             (parsed-pos nil)
             (eol-char nil)
             (crlfp nil)
             (at-eol-p nil)
             (format nil)
             (num-points 0)
             (num-polygons 0)
             (point-properties nil)
             ;; FIXME polygon-properties or poly-properties
             (triangle-properties nil)
             ;; These for CL:READ-FROM-STRING.
             (*readtable* (copy-readtable))
             (*read-default-float-format* 'double-float)
             (*print-readably* nil)
             (*read-eval* nil))
         (declare (dynamic-extent buffer)
                  (fixnum line num-points num-polygons))
         (labels ((input-name ()
                    (or (ignore-errors (namestring input)) input))
                  (buffer= (string buffer-end)
                    (string= string buffer :end2 buffer-end))
                  (nbuffer-string (buffer-end)
                    (make-array buffer-end :element-type 'character :displaced-to buffer))
                  (unread (char)
                    (when unreadp
                      (error "~@<Unreading ~S while ~S is in buffer at line ~A of ~S.~:@>"
                             char (char buffer 0) line (input-name)))
                    (setf (char buffer 0) char unreadp t)
                    nil)
                  (raw-eol-p (char)
                    (case char
                      (#.(remove-duplicates '(#\Return #\Linefeed #\Newline)) t)
                      (t nil)))
                  ;; Considers EOL-CHAR, and when CR, consumes next character.
                  (%eolp (char)
                    (cond ((not (raw-eol-p char)) nil)
                          ((null eol-char) t)
                          ((eql char eol-char)
                           (when crlfp
                             (unless (eql (read-char input nil) #\Linefeed)
                               (error "~@<Missing LF in CRLF newline at line ~A of ~S.~:@>"
                                      line (input-name))))
                           t)
                          (t (error "~@<Inconsistent newline ~A at line ~A of ~S.~:@>"
                                    (eol-name char) line (input-name)))))
                  (inline-whitespace-p (char)
                    (or (eql char #\Space) (eql char #\Tab)))
                  ;; %WHITESPACEP may increment LINE.
                  (%whitespacep (char)
                    (cond ((inline-whitespace-p char) t)
                          ((%eolp char) (incf line) t)
                          (t nil)))
                  ;; Set EOL-CHAR and return non-NIL if CHAR is CR and the
                  ;; next char is not whitespace.
                  ;; If UNREAD is non-NIL, unread the next char if necessary.
                  ;; If UNREAD is NIL, return it instead.
                  (eol/not-whitespace-p (char &key (unread t))
                    (setf eol-char char)
                    (if (not (eql eol-char #\Return)) nil
                        (let ((char (read-char input nil)))
                          (cond
                            ((null char) nil)
                            ((eql char #\Linefeed) (setf crlfp t) nil)
                            ((%whitespacep char) nil)
                            (unread (unread char) t)
                            (t char)))))
                  ;; Advances only in line.
                  (parse (pred &optional what)
                    (let ((pos parsed-pos)
                          (next-char nil))
                      (setf parsed-pos nil)
                      (when (null pos)
                        (cond
                          (at-eol-p (setf pos 0))
                          (t
                           (multiple-value-setq (pos next-char)
                             (read-chars-into-until
                              #'%whitespacep buffer input
                              :eof-error nil
                              :start (if unreadp 1 0)
                              :skip-leading (if unreadp nil #'inline-whitespace-p)))
                           (when unreadp
                             (setf unreadp nil)
                             (when (null pos)
                               (setf pos 1)))
                           (setf next-char (cond ((not (null eol-char))
                                                  (when (eql next-char eol-char)
                                                    (setf at-eol-p t)
                                                    (decf line))
                                                  nil)
                                                 ;; EOL immediately following data.
                                                 ((raw-eol-p next-char)
                                                  (setf at-eol-p t)
                                                  (decf line)
                                                  (eol/not-whitespace-p next-char :unread nil))
                                                 (t nil)))))
                        (cond ((null pos)
                               (error "~@<Expected ~A at end of file ~S.~:@>"
                                      (etypecase pred
                                        (string (or what (prin1-to-string pred)))
                                        (function what))
                                      (input-name)))
                              ((zerop pos)
                               (error "~@<Expected ~A at end of line ~A in ~S.~:@>"
                                      (etypecase pred
                                        (string (or what (prin1-to-string pred)))
                                        (function what))
                                      line (input-name)))
                              ((>= pos (length buffer))
                               (error "~@<Word ~S is too long for the internal buffer ~
                                          at line ~A of ~S.~:@>"
                                      (concatenate 'string (nbuffer-string 32) "...")
                                      line (input-name)))))
                      (locally (declare #+sbcl (sb-ext:muffle-conditions sb-ext:compiler-note))
                        (prog1 (etypecase pred
                                 (string
                                  (unless (buffer= pred pos)
                                    (error "~@<Expected ~A, got ~S at line ~A of ~S.~:@>"
                                           (or what (prin1-to-string pred))
                                           (nbuffer-string pos) line (input-name)))
                                  t)
                                 (function
                                  (let ((result (funcall pred pos)))
                                    (when (null result)
                                      (error "~@<Expected ~A, got ~S at line ~A of ~S.~:@>"
                                             what (nbuffer-string pos) line (input-name)))
                                    result)))
                          (unless (null next-char)
                            (unread next-char))))))
                  ;; Skip trailing data, blank lines and comment lines.
                  (skip-trailing ()
                    (cond
                      (at-eol-p (setf at-eol-p nil))
                      ;; Trailing data in line.
                      ((null (skip-chars-until (lambda (char)
                                                 (cond ((%eolp char)
                                                        (when (null eol-char)
                                                          (eol/not-whitespace-p char))
                                                        t)
                                                       (t nil)))
                                               input :eof-error nil))
                       (return-from skip-trailing nil)))
                    (incf line)
                    (when unreadp
                      (return-from skip-trailing (char buffer 0)))
                    (loop until (null (skip-chars-until (lambda (char)
                                                          (cond ((%whitespacep char) nil)
                                                                (t (unread char) t)))
                                                        input :eof-error nil))
                          ;; obj_info is not mentioned in the official specifications,
                          ;; but seems to be widely supported, e.g.,
                          ;; <https://w3.impa.br/~diego/software/rply/> and
                          ;; <https://python-plyfile.readthedocs.io/en/latest/api.html>.
                          ;; Treat it as a comment.
                          do (parse (lambda (pos)
                                      (cond ((or (buffer= "comment" pos)
                                                 (buffer= "obj_info" pos))
                                             (when (null (skip-chars-until #'%eolp input
                                                                           :eof-error nil))
                                               (return))
                                             (incf line)
                                             t)
                                            ;; Decline to parse.
                                            (t (setf parsed-pos pos)
                                               (return)))))))
                  ;; Could also be named REAL, since complex types are not
                  ;; relevant here, but “expected scalar at…” sounds better.
                  (scalar ()
                    (parse
                     (lambda (pos)
                       (locally (declare #+sbcl (sb-ext:muffle-conditions sb-ext:compiler-note))
                         (ignore-errors (float (read-from-string buffer nil nil :end pos) 1d0))))
                     "scalar"))
                  ;; FIXME Add INDEX which also checks for valid indices.
                  (element-count ()
                    (parse (lambda (pos) (ignore-errors (parse-integer buffer :end pos)))
                           "element count"))
                  (data-type ()
                    (parse (lambda (pos) (ply-to-lisp-type (nbuffer-string pos)))
                           "data type"))
                  (property-name ()
                    (parse (lambda (pos) (subseq buffer 0 pos))
                           "property name"))
                  (property (element)
                    (parse
                     (lambda (pos)
                       (cond
                         ((buffer= "list" pos)
                          (let ((count-type (data-type))
                                (data-type (data-type))
                                (name (property-name)))
                            (cond
                              ;; FIXME CL:FIND or equal chain?
                              ;; Serapeum was suggesting that it might be slower,
                              ;; but on SBCL I think it detects.
                              ((and (eq element :vertex)
                                    (or (equal name "x") (equal name "y") (equal name "z")))
                               (error "~@<Expected ~S to be scalar at line ~A of ~S.~:@>"
                                      name line (input-name)))
                              ;; FIXME Make error with just parse constantly t
                              ;; and drop data-type function.
                              ;; And test this error message.
                              ((not (subtypep count-type 'integer))
                               (error "~@<Expected integer count type, got ~S at line ~A of ~S.~:@>"
                                      count-type line (input-name)))
                              ((and (eq element :face)
                                    (or (equal name "vertex_index") (equal name "vertex_indices"))
                                    (not (subtypep data-type 'integer)))
                               (error "~@<Expected integer type for ~S, got ~S at line ~A of ~S.~:@>"
                                      name data-type line (input-name))))
                            (list name
                                  (ecase format
                                    ;; TODO Can have skip bytes or word if not the one we want.
                                    ;; Here and for :vertex.
                                    ((:little-endian :big-endian)
                                     `(funcall ,(binary-reader data-type format) ,input))
                                    (:text
                                     (cond ((subtypep data-type 'integer)
                                            `(funcall ,#'element-count))
                                           (t `(funcall ,#'scalar)))))
                                  (ecase format
                                    ((:little-endian :big-endian)
                                     `(funcall ,(binary-reader count-type format) ,input))
                                    (:text `(funcall ,#'element-count))))))
                         (t
                          (let ((data-type (ply-to-lisp-type (nbuffer-string pos)))
                                (name (property-name)))
                            (cond
                              ((and (eq element :face)
                                    (or (equal name "vertex_index") (equal name "vertex_indices")))
                               (error "~@<Expected ~S to be list at line ~A of ~S.~:@>"
                                      name line (input-name))))
                            (if (null data-type) nil
                                (list name
                                      (ecase format
                                        ((:little-endian :big-endian)
                                         (if (and (eq element :vertex)
                                                  (find name '("x" "y" "z") :test #'equal)
                                                  (not (eq data-type 'double-float)))
                                             `(float (funcall ,(binary-reader data-type format) ,input) 1d0)
                                             `(funcall ,(binary-reader data-type format) ,input)))
                                        (:text
                                         (cond ((not (subtypep data-type 'integer))
                                                `(funcall ,#'scalar))
                                               ((and (eq element :vertex)
                                                     (find name '("x" "y" "z") :test #'equal))
                                                `(float (funcall ,#'element-count) 1d0))
                                               (t `(funcall ,#'element-count)))))))))))
                     "property type")))
           (declare (inline raw-eol-p inline-whitespace-p %whitespacep
                            parse skip-trailing))
           ;; Skip blank lines.
           (loop until (or unreadp (null (skip-chars-until
                                          (lambda (char)
                                            (cond ((not (%whitespacep char))
                                                   (unread char) t)
                                                  ((raw-eol-p char)
                                                   (when (null eol-char)
                                                     (eol/not-whitespace-p char))
                                                   nil)
                                                  (t nil)))
                                          input :eof-error nil))))
           (parse "ply") (skip-trailing)
           (parse "format")
           (setf format (parse (lambda (pos)
                                 (cond ((buffer= "binary_little_endian" pos) :little-endian)
                                       ((buffer= "binary_big_endian" pos) :big-endian)
                                       ((buffer= "ascii" pos) :text)
                                       (t nil)))
                               "\"binary_little_endian\", \"binary_big_endian\" or \"ascii\""))
           (parse "1.0" "format version \"1.0\"")
           (skip-trailing)
           ;; FIXME Make this a property-type function? and return 'list for the type?
           (loop with done = nil
                 initially (parse (lambda (pos)
                                    (cond ((buffer= "element" pos) t)
                                          ((buffer= "end_header" pos) (setf done t))
                                          (t nil)))
                                  "\"element\" or \"end_header\"")
                 until done
                 do (let ((element (parse (lambda (pos)
                                            (cond ((buffer= "vertex" pos) :vertex)
                                                  ((buffer= "face" pos) :face)
                                                  (t t))))))
                      (ecase element
                        ((:vertex :face)
                         (let ((element-count (element-count)))
                           (skip-trailing)
                           (parse "property")
                           (let ((properties '()))
                             (loop
                               (push (property element) properties) (skip-trailing)
                               (parse (lambda (pos)
                                        (cond ((buffer= "property" pos) t)
                                              ((buffer= "element" pos) (return))
                                              ((buffer= "end_header" pos) (setf done t) (return))
                                              (t nil)))
                                      "\"property\", \"element\" or \"end_header\""))
                             (ecase element
                               (:vertex
                                (loop for name in '("x" "y" "z") do
                                  (unless (find name properties :key #'first :test #'equal)
                                    (error "~@<Expected vertex property ~S at line ~A of ~S.~:@>"
                                           name line (input-name))))
                                (setf num-points element-count
                                      point-properties (nreverse properties)))
                               (:face
                                ;; FIXME Check duplicate.
                                ;; But need to determine the appropriate line number.
                                (unless (or (find "vertex_index" properties :key #'first :test #'equal)
                                            (find "vertex_indices" properties :key #'first :test #'equal))
                                  (error "~@<Expected face property \"vertex_index\" or ~
                                            \"vertex_indices\" at line ~A of ~S.~:@>"
                                         line (input-name)))
                                (setf num-polygons element-count
                                      triangle-properties (nreverse properties)))))))
                        (t
                         (loop
                           (skip-trailing)
                           (parse (lambda (pos)
                                    (cond ((buffer= "property" pos) t)
                                          ((buffer= "element" pos) (return))
                                          ((buffer= "end_header" pos) (setf done t) (return))
                                          (t nil)))
                                  "\"property\", \"element\" or \"end_header\""))))))
           (case format
             ((:little-endian :big-endian)
              ;; No calculating line number because it is no longer
              ;; accurate in the binary section anyway.
              ;; Wait, is there even any error to report in the binary
              ;; section?
              (unless at-eol-p
                (skip-chars-until (lambda (c) (eql c #\Linefeed)) input))
              (ensure-bivalent-binary-stream input)))
           (funcall
            (compile
             nil
             ;; FIXME The warning.
             `(lambda ()
                (let ((points (make-array ,(the array-length (* 3 num-points))
                                          :element-type 'double-float))
                      (cells (make-array ,(the array-length (* 3 num-polygons))
                                         :element-type 'array-index)))
                  ;; FIXME Var names
                  (loop for j below (length points) by 3 do
                        ,@(if (eq format :text) `((funcall ,#'skip-trailing)) '())
                        ,@(loop for (name value count) in point-properties
                                for coord-offset = (position name '("x" "y" "z") :test #'equal)
                                collect (cond
                                          ((not (null coord-offset))
                                           `(setf (aref points (+ j ,coord-offset)) ,value))
                                          ((null count) value)
                                          (t `(loop repeat ,count do ,value)))))
                  (loop with i fixnum = 0 repeat ,num-polygons do
                        ,@(if (eq format :text) `((funcall ,#'skip-trailing)) '())
                        ,@(loop for (name value count) in triangle-properties
                                collect (cond
                                          ((or (equal name "vertex_index")
                                               (equal name "vertex_indices"))
                                           ;; FIXME Not an element-count.
                                           ;; The error message is misleading like this.
                                           `(when (eql ,count 3)
                                              (loop repeat 3 for value = ,value do
                                                (setf (aref cells i) value)
                                                (when (>= value ,num-points)
                                                  ;; FIXME at line when :TEXT.
                                                  (error "~@<Point index ~A is out of bounds ~
                                                             of ~A point~:P.~:@>"
                                                         value ,num-points))
                                                (incf i))))
                                          ((null count) value)
                                          (t `(loop repeat ,count do ,value))))
                        finally (unless (eql i (length cells))
                                  (setf cells (subseq cells 0 i))))
                  (make-instance 'mesh:triangle-mesh :points points :cells cells)))))))))
    (pathname
     (uiop:with-input-file (input input) ; Bivalent on SBCL
       (deserialize-ply input)))))

;;;** Quartet
;;;
;;; Output format of https://github.com/crawforddoran/quartet.

(declaim (ftype (function ((or stream pathname))
                          (values mesh:tetrahedral-mesh &optional))
                deserialize-quartet))
(defun deserialize-quartet (input)
  "Deserialize a tetrahedral mesh from INPUT of format Quartet."
  (declare (optimize speed)
           #+sbcl (sb-ext:muffle-conditions sb-ext:code-deletion-note)
           (inline read-chars-into-until skip-chars-until))
  (etypecase input
    (stream
     (ensure-character-stream input)
     (with-standard-io-syntax
       (let ((buffer (make-string 128))
             (unreadp nil)
             (line 1)
             (eol-char nil)
             (crlfp nil)
             (at-eol-p nil)
             (in-comment-p nil)
             (num-points 0)
             (num-cells 0)
             ;; These for CL:READ-FROM-STRING.
             (*readtable* (copy-readtable))
             (*read-default-float-format* 'double-float)
             (*print-readably* nil)
             (*read-eval* nil))
         (declare (dynamic-extent buffer)
                  (fixnum line num-points num-cells))
         (labels ((input-name ()
                    (or (ignore-errors (namestring input)) input))
                  (buffer= (string buffer-end)
                    (string= string buffer :end2 buffer-end))
                  (nbuffer-string (buffer-end)
                    (make-array buffer-end :element-type 'character :displaced-to buffer))
                  (unread (char)
                    (when unreadp
                      (error "~@<Unreading ~S while ~S is in buffer at line ~A of ~S.~:@>"
                             char (char buffer 0) line (input-name)))
                    (setf (char buffer 0) char unreadp t)
                    nil)
                  (raw-eol-p (char)
                    (case char
                      (#.(remove-duplicates '(#\Return #\Linefeed #\Newline)) t)
                      (t nil)))
                  ;; Considers EOL-CHAR, and when CR, consumes next character.
                  (%eolp (char)
                    (cond ((not (raw-eol-p char)) nil)
                          ((null eol-char) t)
                          ((eql char eol-char)
                           (when crlfp
                             (unless (eql (read-char input nil) #\Linefeed)
                               (error "~@<Missing LF in CRLF newline at line ~A of ~S.~:@>"
                                      line (input-name))))
                           t)
                          (t (error "~@<Inconsistent newline ~A at line ~A of ~S.~:@>"
                                    (eol-name char) line (input-name)))))
                  ;; %INLINE-WHITESPACE-P and %WHITESPACEP are meant to
                  ;; be called in a streaming mode, i.e., from
                  ;; READ-CHARS-INTO-UNTIL or SKIP-CHARS-UNTIL.
                  ;;
                  ;; IN-COMMENT-P could be closed over here, but making
                  ;; this an anonymous function increases consing.
                  (%inline-whitespace-p (char)
                    (cond ((or (eql char #\Space) (eql char #\Tab)) t)
                          ((%eolp char) (setf in-comment-p nil) nil)
                          (in-comment-p t)
                          ((eql char #\#) (setf in-comment-p t) t)
                          (t nil)))
                  ;; %WHITESPACEP is an inlined %INLINE-WHITESPACE-P,
                  ;; adjusted to accept newlines, to be more efficient.
                  ;; It also increments LINE.
                  ;; Normally %INLINE-WHITESPACE-P is followed by calls
                  ;; to %WHITESPACEP, so the line cannot be incremented
                  ;; there.
                  ;; IN-COMMENT-P cannot be closed over here, because this
                  ;; function is invoked just once in PARSE.
                  (%whitespacep (char)
                    (cond ((or (eql char #\Space) (eql char #\Tab)) t)
                          ((%eolp char) (incf line) (setf in-comment-p nil) t)
                          (in-comment-p t)
                          ((eql char #\#) (setf in-comment-p t) t)
                          (t nil)))
                  ;; Set EOL-CHAR and return non-NIL if CHAR is CR and the
                  ;; next char is not whitespace.
                  ;; If UNREAD is non-NIL, unread the next char if necessary.
                  ;; If UNREAD is NIL, return it instead.
                  (eol/not-whitespace-p (char &key (unread t))
                    (setf eol-char char)
                    (if (not (eql eol-char #\Return)) nil
                        (let ((char (read-char input nil)))
                          (cond
                            ((null char) nil)
                            ((eql char #\Linefeed) (setf crlfp t) nil)
                            ((%whitespacep char) nil)
                            (unread (unread char) t)
                            (t char)))))
                  ;; Advances only in line.
                  (parse (pred &optional what)
                    (let ((pos nil)
                          (next-char nil))
                      (cond
                        (at-eol-p (setf pos 0))
                        (t
                         (multiple-value-setq (pos next-char)
                           (read-chars-into-until
                            #'%whitespacep buffer input
                            :eof-error nil
                            :start (if unreadp 1 0)
                            :skip-leading (if unreadp nil #'%inline-whitespace-p)))
                         (when unreadp
                           (setf unreadp nil)
                           (when (null pos)
                             (setf pos 1)))
                         (setf next-char (cond ((not (null eol-char))
                                                (when (eql next-char eol-char)
                                                  (setf at-eol-p t)
                                                  (decf line))
                                                nil)
                                               ;; EOL immediately following data.
                                               ((raw-eol-p next-char)
                                                (setf at-eol-p t)
                                                (decf line)
                                                (eol/not-whitespace-p next-char :unread nil))
                                               (t nil)))))
                      (cond ((null pos)
                             (error "~@<Expected ~A at end of file ~S.~:@>"
                                    (etypecase pred
                                      (string (or what (prin1-to-string pred)))
                                      (function what))
                                    (input-name)))
                            ((zerop pos)
                             (error "~@<Expected ~A at end of line ~A in ~S.~:@>"
                                    (etypecase pred
                                      (string (or what (prin1-to-string pred)))
                                      (function what))
                                    line (input-name)))
                            ((>= pos (length buffer))
                             (error "~@<Word ~S is too long for the internal buffer ~
                                        at line ~A of ~S.~:@>"
                                    (concatenate 'string (nbuffer-string 32) "...")
                                    line (input-name))))
                      (locally (declare #+sbcl (sb-ext:muffle-conditions sb-ext:compiler-note))
                        (prog1 (etypecase pred
                                 (string
                                  (unless (buffer= pred pos)
                                    (error "~@<Expected ~A, got ~S at line ~A of ~S.~:@>"
                                           (or what (prin1-to-string pred))
                                           (nbuffer-string pos) line (input-name)))
                                  t)
                                 (function
                                  (let ((result (funcall pred pos)))
                                    (when (null result)
                                      (error "~@<Expected ~A, got ~S at line ~A of ~S.~:@>"
                                             what (nbuffer-string pos) line (input-name)))
                                    result)))
                          (unless (null next-char)
                            (unread next-char))))))
                  (skip-to-eol ()
                    ;; Comments end at EOL, so they are definitely done after this.
                    (setf in-comment-p nil)
                    (cond
                      (at-eol-p (setf at-eol-p nil))
                      ;; Trailing data or comments in line.
                      ((null (skip-chars-until (lambda (char)
                                                 (cond ((%eolp char)
                                                        (when (null eol-char)
                                                          (eol/not-whitespace-p char))
                                                        t)
                                                       (t nil)))
                                               input :eof-error nil))
                       (return-from skip-to-eol nil)))
                    (incf line))
                  ;; Skip trailing data, blank lines and comment lines.
                  (skip-trailing ()
                    (skip-to-eol)
                    (when unreadp
                      (return-from skip-trailing (char buffer 0)))
                    (skip-chars-until (lambda (char)
                                        (cond ((%whitespacep char) nil)
                                              (t (unread char) t)))
                                      input :eof-error nil))
                  ;; Named TALLY so no need to shadow CL:COUNT.
                  (tally (&optional (what "count"))
                    (parse (lambda (pos) (ignore-errors (parse-integer buffer :end pos)))
                           what))
                  ;; Could also be named REAL, since complex types are not
                  ;; relevant here, but “expected scalar at…” sounds better.
                  (scalar ()
                    (parse
                     (lambda (pos)
                       (locally (declare #+sbcl (sb-ext:muffle-conditions sb-ext:compiler-note))
                         (ignore-errors
                          ;; TODO: Remove when Clasp bug fixed.
                          #+clasp (coerce (read-from-string buffer nil nil :end pos) 'double-float)
                          #-clasp (float (read-from-string buffer nil nil :end pos) 1d0))))
                     "scalar"))
                  (index ()
                    (let ((index (parse
                                  (lambda (pos)
                                    (ignore-errors (parse-integer buffer :end pos)))
                                  "index")))
                      ;; Leave NULL in the declaration lest SBCL complain incorrectly.
                      (declare ((or null fixnum) index))
                      (when (or (minusp index) (>= index num-points))
                        (error "~@<Point index ~A is out of bounds ~
                                   of ~A point~:P at line ~A of ~S.~:@>"
                               index num-points line (input-name)))
                      index)))
           (declare (inline raw-eol-p %inline-whitespace-p %whitespacep
                            parse skip-to-eol skip-trailing))
           ;; Skip blank and comment lines (extension to format output
           ;; by Quartet).
           (loop until (or unreadp (null (skip-chars-until
                                          (lambda (char)
                                            (cond ((not (%whitespacep char))
                                                   (unread char) t)
                                                  ((raw-eol-p char)
                                                   (when (null eol-char)
                                                     (eol/not-whitespace-p char))
                                                   nil)
                                                  (t nil)))
                                          input :eof-error nil))))
           (parse "tet")
           (setf num-points (tally "point count")
                 num-cells (tally "cell count"))
           (skip-trailing)
           (let ((points (make-array (* 3 num-points) :element-type 'double-float))
                 (cells (make-array (* 4 num-cells) :element-type 'array-index)))
             (loop with j fixnum = 0 repeat num-points do
               (setf (aref points j) (scalar)) (incf j)
               (setf (aref points j) (scalar)) (incf j)
               (setf (aref points j) (scalar)) (incf j)
               (skip-trailing))
             (loop with i fixnum = 0 repeat num-cells do
               (setf (aref cells i) (index)) (incf i)
               (setf (aref cells i) (index)) (incf i)
               (setf (aref cells i) (index)) (incf i)
               (setf (aref cells i) (index)) (incf i)
               (skip-trailing))
             (make-instance 'mesh:tetrahedral-mesh :points points :cells cells))))))
    (pathname
     (uiop:with-input-file (input input :element-type 'character)
       (deserialize-quartet input)))))

;;;** STL

;;; Some resources describing the format, which is loosely defined:
;;;
;;; - Sustainability of Digital Formats entry for the STL format:
;;;   <https://www.loc.gov/preservation/digital/formats/fdd/fdd000504.shtml>
;;; - Marshall Burns's description of the STL format:
;;;   <https://www.fabbers.com/tech/STL_Format>
;;; - Wikipedia entry for the STL format:
;;;   <https://en.wikipedia.org/wiki/STL_(file_format)>
;;; - John Burkardt's description of the ASCII and binary STL formats:
;;;   <https://people.math.sc.edu/Burkardt/data/stla/stla.html>,
;;;   <https://people.math.sc.edu/Burkardt/data/stlb/stlb.html>
;;; - Paul Bourke's description of the STL format:
;;;   <http://paulbourke.net/dataformats/stl/>

;;; TODO Keep serializers first?

;;; TODO Add some benchmarking?
;;; In-line here for now.

;;; FIXME Find somewhere which overwrites by default.
;;; I believe I had found that. AHA numpy-file-format:store-array!!
;;; Here it seems to me to make more sense to overwrite, since the user
;;; can pass a stream if they want to check if the file exists.
;;; So don't want to pass the open options to this function.
;;; And without overwriting, passing a pathname is useless except the
;;; first time.
;;;
;;; Well, exactly, my contour function was superseding by default.
;;; Though I may not make it write directly.
;;; Actually, yeah, making it not write is fine if I provide
;;; a serialize function that overwrites by default.
;;; However, think about a generic serialize function whether it should
;;; overwrite.
;;; What does SICL do, etc.?

(declaim (ftype (function (mesh:triangle-mesh
                           (or stream pathname)
                           &key (:format (member :binary :text)))
                          (values null &optional))
                serialize-stl))
(defun serialize-stl (mesh output &key (format :binary))
  "Serialize MESH to OUTPUT in STL format.
FORMAT can be :BINARY (the default) for binary STL or :TEXT for
text (ASCII) STL."
  (declare (optimize speed))
  (etypecase output
    (stream
     (let ((points (mesh:points mesh))
           (cells (mesh:cells mesh)))
       (declare ((simple-array double-float (*)) points)
                ((simple-array array-index (*)) cells))
       (ecase format
         (:binary
          (ensure-binary-stream output)
          (write-sequence (make-array 80 :element-type '(unsigned-byte 8)
                                         :initial-element 0)
                          output) ; Header
          (nibbles:write-ub32/le (floor (length cells) 3) output)
          (loop for i below (length cells) by 3 do
            (let* ((j (* 3 (aref cells (+ i 0))))
                   (x1 (aref points (+ j 0)))
                   (y1 (aref points (+ j 1)))
                   (z1 (aref points (+ j 2)))
                   (j (* 3 (aref cells (+ i 1))))
                   (x2 (aref points (+ j 0)))
                   (y2 (aref points (+ j 1)))
                   (z2 (aref points (+ j 2)))
                   (j (* 3 (aref cells (+ i 2))))
                   (x3 (aref points (+ j 0)))
                   (y3 (aref points (+ j 1)))
                   (z3 (aref points (+ j 2))))
              (multiple-value-bind (nx ny nz) (triangle-normal x1 y1 z1 x2 y2 z2 x3 y3 z3)
                (nibbles:write-ieee-single/le (float nx 1f0) output)
                (nibbles:write-ieee-single/le (float ny 1f0) output)
                (nibbles:write-ieee-single/le (float nz 1f0) output))
              (nibbles:write-ieee-single/le (float x1 1f0) output)
              (nibbles:write-ieee-single/le (float y1 1f0) output)
              (nibbles:write-ieee-single/le (float z1 1f0) output)
              (nibbles:write-ieee-single/le (float x2 1f0) output)
              (nibbles:write-ieee-single/le (float y2 1f0) output)
              (nibbles:write-ieee-single/le (float z2 1f0) output)
              (nibbles:write-ieee-single/le (float x3 1f0) output)
              (nibbles:write-ieee-single/le (float y3 1f0) output)
              (nibbles:write-ieee-single/le (float z3 1f0) output)
              ;; Attribute byte count — should be zero.
              (nibbles:write-ub16/le 0 output))))
         (:text
          (ensure-character-stream output)
          (let ((*print-pretty* nil)
                (*read-default-float-format* 'double-float))
            (write-string #.(format nil "solid~C" #\Linefeed) output)
            (loop for i below (length cells) by 3 do
              (let* ((j (* 3 (aref cells (+ i 0))))
                     (x1 (aref points (+ j 0)))
                     (y1 (aref points (+ j 1)))
                     (z1 (aref points (+ j 2)))
                     (j (* 3 (aref cells (+ i 1))))
                     (x2 (aref points (+ j 0)))
                     (y2 (aref points (+ j 1)))
                     (z2 (aref points (+ j 2)))
                     (j (* 3 (aref cells (+ i 2))))
                     (x3 (aref points (+ j 0)))
                     (y3 (aref points (+ j 1)))
                     (z3 (aref points (+ j 2))))
                (declare #+sbcl (sb-ext:muffle-conditions sb-ext:compiler-note))
                ;; Save space by omitting indentation.
                (write-string "facet normal " output)
                (multiple-value-bind (nx ny nz) (triangle-normal x1 y1 z1 x2 y2 z2 x3 y3 z3)
                  (princ nx output) (write-char #\Space output)
                  (princ ny output) (write-char #\Space output)
                  (princ nz output))
                (write-string #.(format nil "~Couter loop~Cvertex "
                                        #\Linefeed #\Linefeed)
                              output)
                (princ x1 output) (write-char #\Space output)
                (princ y1 output) (write-char #\Space output)
                (princ z1 output)
                (write-string #.(format nil "~Cvertex " #\Linefeed) output)
                (princ x2 output) (write-char #\Space output)
                (princ y2 output) (write-char #\Space output)
                (princ z2 output)
                (write-string #.(format nil "~Cvertex " #\Linefeed) output)
                (princ x3 output) (write-char #\Space output)
                (princ y3 output) (write-char #\Space output)
                (princ z3 output)
                (write-string #.(format nil "~Cendloop~Cendfacet~C"
                                        #\Linefeed #\Linefeed #\Linefeed)
                              output)))
            (write-string #.(format nil "endsolid~C" #\Linefeed) output)
            nil)))))
    (pathname
     (ecase format
       (:binary
        (uiop:with-output-file (output output :element-type '(unsigned-byte 8)
                                              :if-exists :supersede)
          (serialize-stl mesh output :format format)))
       (:text
        (uiop:with-output-file (output output :element-type 'character
                                              :if-exists :supersede)
          (serialize-stl mesh output :format format)))))))

(declaim (ftype (function (stream) (values mesh:triangle-mesh &optional))
                deserialize-stl/binary))
(defun deserialize-stl/binary (input)
  "Deserialize a triangle mesh from INPUT of format binary STL."
  (declare (optimize speed))
  (let ((discard (make-array 80 :element-type '(unsigned-byte 8))))
    (declare (dynamic-extent discard))
    (read-sequence discard input)
    (let* ((num-triangles (nibbles:read-ub32/le input))
           (cells (make-array (* 9 num-triangles) :element-type 'double-float)))
      (loop for i fixnum below (length cells) by 9 do
        (read-sequence discard input :end 12) ; Triangle normal
        (locally (declare #+sbcl (sb-ext:muffle-conditions sb-ext:compiler-note))
          (setf (aref cells (+ i 0)) (float (nibbles:read-ieee-single/le input) 1d0))
          (setf (aref cells (+ i 1)) (float (nibbles:read-ieee-single/le input) 1d0))
          (setf (aref cells (+ i 2)) (float (nibbles:read-ieee-single/le input) 1d0))
          (setf (aref cells (+ i 3)) (float (nibbles:read-ieee-single/le input) 1d0))
          (setf (aref cells (+ i 4)) (float (nibbles:read-ieee-single/le input) 1d0))
          (setf (aref cells (+ i 5)) (float (nibbles:read-ieee-single/le input) 1d0))
          (setf (aref cells (+ i 6)) (float (nibbles:read-ieee-single/le input) 1d0))
          (setf (aref cells (+ i 7)) (float (nibbles:read-ieee-single/le input) 1d0))
          (setf (aref cells (+ i 8)) (float (nibbles:read-ieee-single/le input) 1d0)))
        ;; Attribute byte count — should be zero.
        (read-sequence discard input :end 2))
      (indexate-triangle-mesh cells))))

;;; FIXME How much error checking to put in binary readers?
;;; Basically need to be very flexible.

;;; Aha, there is a difference in accepting on purpose weird
;;; formats that I've detected that other implementations accept,
;;; and accepting common variations of the format.
;;; And I cannot be looking at everyone else's code...

(declaim (ftype (function (stream) (values mesh:triangle-mesh &optional))
                deserialize-stl/text))
(defun deserialize-stl/text (input)
  "Deserialize a triangle mesh from INPUT of format text STL."
  (declare (optimize speed)
           #+sbcl (sb-ext:muffle-conditions sb-ext:code-deletion-note)
           (inline read-chars-into-until skip-chars-until))
  (with-standard-io-syntax
    (let ((buffer (make-string 128))
          (unreadp nil)
          (line 1)
          (eol-char nil)
          (crlfp nil)
          (at-eol-p nil)
          ;; These for CL:READ-FROM-STRING.
          (*readtable* (copy-readtable))
          (*read-default-float-format* 'double-float)
          (*print-readably* nil)
          (*read-eval* nil))
      (declare (dynamic-extent buffer)
               (fixnum line))
      (labels ((input-name ()
                 (or (ignore-errors (namestring input)) input))
               (buffer= (string buffer-end)
                 (string= string buffer :end2 buffer-end))
               (nbuffer-string (buffer-end)
                 (make-array buffer-end :element-type 'character :displaced-to buffer))
               (unread (char)
                 (when unreadp
                   (error "~@<Unreading ~S while ~S is in buffer at line ~A of ~S.~:@>"
                          char (char buffer 0) line (input-name)))
                 (setf (char buffer 0) char unreadp t)
                 nil)
               (raw-eol-p (char)
                 (case char
                   (#.(remove-duplicates '(#\Return #\Linefeed #\Newline)) t)
                   (t nil)))
               ;; Considers EOL-CHAR, and when CR, consumes next character.
               (%eolp (char)
                 (cond ((not (raw-eol-p char)) nil)
                       ((null eol-char) t)
                       ((eql char eol-char)
                        (when crlfp
                          (unless (eql (read-char input nil) #\Linefeed)
                            (error "~@<Missing LF in CRLF newline at line ~A of ~S.~:@>"
                                   line (input-name))))
                        t)
                       (t (error "~@<Inconsistent newline ~A at line ~A of ~S.~:@>"
                                 (eol-name char) line (input-name)))))
               (inline-whitespace-p (char)
                 (or (eql char #\Space) (eql char #\Tab)))
               ;; %WHITESPACEP may increment LINE.
               (%whitespacep (char)
                 (cond ((inline-whitespace-p char) t)
                       ((%eolp char) (incf line) t)
                       (t nil)))
               ;; Set EOL-CHAR and return non-NIL if CHAR is CR and the
               ;; next char is not whitespace.
               ;; If UNREAD is non-NIL, unread the next char if necessary.
               ;; If UNREAD is NIL, return it instead.
               (eol/not-whitespace-p (char &key (unread t))
                 (setf eol-char char)
                 (if (not (eql eol-char #\Return)) nil
                     (let ((char (read-char input nil)))
                       (cond
                         ((null char) nil)
                         ((eql char #\Linefeed) (setf crlfp t) nil)
                         ((%whitespacep char) nil)
                         (unread (unread char) t)
                         (t char)))))
               ;; Advances only in line.
               (parse (pred &optional what)
                 (let ((pos nil)
                       (next-char nil))
                   (cond
                     (at-eol-p (setf pos 0))
                     (t
                      (multiple-value-setq (pos next-char)
                        (read-chars-into-until
                         #'%whitespacep buffer input
                         :eof-error nil
                         :start (if unreadp 1 0)
                         :skip-leading (if unreadp nil #'inline-whitespace-p)))
                      (when unreadp
                        (setf unreadp nil)
                        (when (null pos)
                          (setf pos 1)))
                      (setf next-char (cond ((not (null eol-char))
                                             (when (eql next-char eol-char)
                                               (setf at-eol-p t)
                                               (decf line))
                                             nil)
                                            ;; EOL immediately following data.
                                            ((raw-eol-p next-char)
                                             (setf at-eol-p t)
                                             (decf line)
                                             (eol/not-whitespace-p next-char :unread nil))
                                            (t nil)))))
                   (cond ((null pos)
                          (error "~@<Expected ~A at end of file ~S.~:@>"
                                 (etypecase pred
                                   (string (or what (prin1-to-string pred)))
                                   (function what))
                                 (input-name)))
                         ((zerop pos)
                          (error "~@<Expected ~A at end of line ~A in ~S.~:@>"
                                 (etypecase pred
                                   (string (or what (prin1-to-string pred)))
                                   (function what))
                                 line (input-name)))
                         ((>= pos (length buffer))
                          (error "~@<Word ~S is too long for the internal buffer ~
                                     at line ~A of ~S.~:@>"
                                 (concatenate 'string (nbuffer-string 32) "...")
                                 line (input-name))))
                   (locally (declare #+sbcl (sb-ext:muffle-conditions sb-ext:compiler-note))
                     (prog1 (etypecase pred
                              (string
                               (unless (buffer= pred pos)
                                 (error "~@<Expected ~A, got ~S at line ~A of ~S.~:@>"
                                        (or what (prin1-to-string pred))
                                        (nbuffer-string pos) line (input-name)))
                               t)
                              (function
                               (let ((result (funcall pred pos)))
                                 (when (null result)
                                   (error "~@<Expected ~A, got ~S at line ~A of ~S.~:@>"
                                          what (nbuffer-string pos) line (input-name)))
                                 result)))
                       (unless (null next-char)
                         (unread next-char))))))
               ;; Skip trailing data, blank lines and comment lines.
               (skip-trailing ()
                 (cond
                   (at-eol-p (setf at-eol-p nil))
                   ;; Trailing data in line.
                   ((null (skip-chars-until (lambda (char)
                                              (cond ((%eolp char)
                                                     (when (null eol-char)
                                                       (eol/not-whitespace-p char))
                                                     t)
                                                    (t nil)))
                                            input :eof-error nil))
                    (return-from skip-trailing nil)))
                 (incf line)
                 (when unreadp
                   (return-from skip-trailing (char buffer 0)))
                 (skip-chars-until (lambda (char)
                                     (cond ((%whitespacep char) nil)
                                           (t (unread char) t)))
                                   input :eof-error nil))
               ;; Could also be named REAL, since complex types are not
               ;; relevant here, but “expected scalar at…” sounds better.
               (scalar ()
                 (parse
                  (lambda (pos)
                    (locally (declare #+sbcl (sb-ext:muffle-conditions sb-ext:compiler-note))
                      (ignore-errors (float (read-from-string buffer nil nil :end pos) 1d0))))
                  "scalar")))
        (declare (inline raw-eol-p inline-whitespace-p %whitespacep
                         parse skip-trailing))
        ;; Skip blank lines.
        (loop until (or unreadp (null (skip-chars-until
                                       (lambda (char)
                                         (cond ((not (%whitespacep char))
                                                (unread char) t)
                                               ((raw-eol-p char)
                                                (when (null eol-char)
                                                  (eol/not-whitespace-p char))
                                                nil)
                                               (t nil)))
                                       input :eof-error nil))))
        (parse "solid") (skip-trailing)
        (let ((cells (make-array 4096 :element-type 'double-float
                                      :adjustable t :fill-pointer 0)))
          (loop
            (parse (lambda (pos)
                     (cond ((buffer= "facet" pos) t)
                           ((buffer= "endsolid" pos) (return))
                           (t nil)))
                   "\"facet\" or \"endsolid\"")
            (parse "normal") (skip-trailing)
            (parse "outer") (parse "loop") (skip-trailing)
            (loop repeat 3 do
              (parse "vertex")
              (vector-push-extend (scalar) cells)
              (vector-push-extend (scalar) cells)
              (vector-push-extend (scalar) cells)
              (skip-trailing))
            (parse "endloop") (skip-trailing)
            (parse "endfacet") (skip-trailing))
          (indexate-triangle-mesh cells))))))

;;; It can happen that binary STL files start with “solid” [1].
;;; To distinguish the binary and text formats, do like meshio and check
;;; if the number of triangles advertised by the file, when interpreted
;;; as binary, matches the file size.
;;; If it does, it is binary, otherwise text.
;;;
;;; This is also safer than matching a leading “solid” in text STL files
;;; because it means whitespace before “solid” can be ignored.
;;; Otherwise the number of triangles would be decoded from the arbitrary
;;; sequence of characters at offset 80, likely resulting in excessive
;;; memory allocation and definitely in garbage data.
;;;
;;; [1]: https://stackoverflow.com/questions/7377954/how-to-detect-that-this-is-a-valid-valid-binary-stlstereolithography-file/7394842#comment61882471_7394842
(declaim (ftype (function ((or stream pathname))
                          (values mesh:triangle-mesh &optional))
                deserialize-stl))
(defun deserialize-stl (input)
  "Deserialize a triangle mesh from INPUT of format STL."
  (flet ((binaryp (stream)
           (let ((position (file-position stream))
                 (length (file-length stream)))
             (when (< (- length position) 84)
               (return-from binaryp nil))
             (let ((num-triangles (prog2 (file-position stream (+ position 80))
                                      (nibbles:read-ub32/le stream)
                                    (file-position stream position))))
               (eql length (+ 80            ; header
                              4             ; triangle count
                              (* (+ (* 3 4) ; normal
                                    (* 9 4) ; points
                                    2)      ; attribute byte count
                                 num-triangles)))))))
    (etypecase input
      (stream
       #+clasp
       (progn
         (ensure-binary-stream input)
         (when (binaryp input)
           (return-from deserialize-stl
             (deserialize-stl/binary input)))
         (ensure-character-stream input)
         (deserialize-stl/text input))
       #-clasp
       (let ((element-type (stream-element-type input)))
         (unless (or (subtypep element-type 'character) ; Possibly bivalent on SBCL
                     (a:type= element-type '(unsigned-byte 8)))
           (error "~@<Expected character or octet stream, got ~S stream.~:@>"
                  element-type))
         (when (binaryp input)
           (return-from deserialize-stl
             (deserialize-stl/binary input)))
         (unless (subtypep element-type 'character)
           (error "~@<Cannot deserialize text STL mesh from ~S stream.~:@>"
                  element-type))
         (deserialize-stl/text input)))
      (pathname
       (uiop:with-input-file (input input :element-type '(unsigned-byte 8))
         (when (binaryp input)
           (return-from deserialize-stl
             (deserialize-stl/binary input)))
         #+clasp
         (progn
           (ensure-character-stream input)
           (deserialize-stl/text input)))
       ;; Bivalent streams are slower on SBCL, so reopen the file when
       ;; text format.
       #-clasp
       (uiop:with-input-file (input input :element-type 'character)
         (deserialize-stl/text input))))))

;;;** VTK
;;; REVIEW
;;;
;;; Design considerations:
;;; - The types, seems a little fragile the tests for fixnum, etc.
;;;   Maybe always use upgraded-array-element-type?
;;; - Little endian or big endian?
;;;   Configurable? '(:binary :little-endian)?
;;;   Since it cannot be detected.
;;; - Which version to use?
;;;   ParaView is now on 5.1, which is what meshio uses.
;;; - Eventually allow other kinds of field data.
;;;
;;; - Mention in credits that meshio was a great help in comparing the formats,
;;;   i.e., looking at its output.
;;;
;;;  (re ocd, lol it's either I use meshio to generate the VTK, or PyVista, which
;;;  adds up to the same thing.
;;;  Or like looking at someone else's file.
;;;   also, if vtk file format not documented, I would just look at its source,
;;;   and not worry about any issues. (though for gpl it could be more unsettling))
;;;
;;; Apparently big endian regardless. Even meshio does this.
;;; <https://vtk.org/Wiki/VTK/Writing_VTK_files_using_python#%22legacy%22>
;;; But that's not how I understand the documentation of the file format.
;;; I will see what F3D does, and if it can read my files and meshio too, I will do that.
;;;
;;; Left TODO:
;;; - implement format-octet-data; need to add :u16 etc to types.
;;; - implement binary vtk serialization
;;; - port the other serializers to this format.

(declaim (ftype (function (vector
                           stream
                           &key (:columns (and fixnum (integer 1 *)))
                           (:separator character)
                           (:newline character))
                          (values null &optional))
                write-char-sequence))
(defun write-char-sequence (sequence stream &key (columns 1)
                                               (separator #\Space)
                                               (newline #\Linefeed))
  "Write SEQUENCE (actually a vector) to STREAM.
Write COLUMNS elements separated by SEPARATOR, then NEWLINE, repeating
until the end of SEQUENCE."
  (declare (optimize speed)
           #+sbcl (sb-ext:muffle-conditions sb-ext:compiler-note))
  (macrolet ((with-specialized-sequence ((sequence) &body body)
               `(let ((type (array-element-type ,sequence)))
                  (cond
                    ,@(loop for type in `(fixnum
                                          (signed-byte 8)
                                          (signed-byte 16)
                                          (signed-byte 32)
                                          (signed-byte 64)
                                          ,(upgraded-array-element-type
                                            '(and fixnum unsigned-byte))
                                          (unsigned-byte 8)
                                          (unsigned-byte 16)
                                          (unsigned-byte 32)
                                          (unsigned-byte 64)
                                          single-float
                                          double-float)
                            collect `((equal type ',type)
                                      (locally (declare ((simple-array ,type (*)) ,sequence))
                                        ,@body)))
                    (t (error "~@<Writing ~S sequences is unsupported.~:@>"
                              (type-of sequence)))))))
    (let ((columns-1 (1- columns)))
      (cond ((plusp columns-1)
             (with-specialized-sequence (sequence)
               (loop with i = 0 while (< i (length sequence))
                     do (loop repeat columns-1 do
                       (princ (aref sequence i) stream)
                       (write-char separator stream)
                       (incf i))
                        (princ (aref sequence i) stream)
                        (write-char newline stream)
                        (incf i))))
            (t (with-specialized-sequence (sequence)
                 (loop for element across sequence
                       do (princ element stream)
                          (write-char newline stream))))))))

(defmacro format-chars (stream &rest args)
  (a:once-only (stream)
    `(progn
       ,@(loop for arg = (loop while (typep (car args) '(or character string))
                               collect (string (pop args)) into strings
                               finally (return
                                         (if (plusp (length strings))
                                             (apply #'concatenate 'string strings)
                                             (pop args))))
               while arg
               collect
               (cond
                 ((stringp arg)
                  (if (eql 1 (length arg))
                      `(write-char ,(char arg 0) ,stream)
                      `(write-string ,arg ,stream)))
                 ((or (not (listp arg))
                      (not (keywordp (first arg))))
                  `(princ ,arg ,stream))
                 ((eq :string (first arg))
                  (assert (null (nthcdr 2 arg)))
                  `(write-string ,(second arg) ,stream))
                 ((eq :sequence (first arg))
                  `(write-char-sequence ,(second arg) ,stream ,@(nthcdr 2 arg)))
                 (t (error "~@<Data specifier ~S is unrecognized.~:@>" arg)))))))

(declaim (ftype (function (vector stream &key (:byte-order (member :little-endian :big-endian)))
                          (values null &optional))
                write-octet-sequence))
(defun write-octet-sequence (sequence stream &key (byte-order :little-endian))
  "Write SEQUENCE (actually a vector) to STREAM."
  (declare (optimize speed))
  (let ((type (array-element-type sequence)))
    (let ((upgraded-fixnum-length
            (ash 1 (1+ (floor (log (integer-length most-positive-fixnum) 2))))))
      (cond ((eq type 'fixnum)
             (setf type `(signed-byte ,upgraded-fixnum-length)))
            ((equal type (upgraded-array-element-type '(and fixnum unsigned-byte)))
             (setf type `(unsigned-byte ,upgraded-fixnum-length)))))
    (ecase byte-order
      (:little-endian
       (cond
         ((listp type)
          (destructuring-bind (type bit-size) type
            (ecase type
              (signed-byte
               (ecase bit-size
                 (8 (write-sequence sequence stream))
                 (16 (nibbles:write-sb16/le-sequence sequence stream))
                 (32 (nibbles:write-sb32/le-sequence sequence stream))
                 (64 (nibbles:write-sb64/le-sequence sequence stream))))
              (unsigned-byte
               (ecase bit-size
                 (8 (write-sequence sequence stream))
                 (16 (nibbles:write-ub16/le-sequence sequence stream))
                 (32 (nibbles:write-ub32/le-sequence sequence stream))
                 (64 (nibbles:write-ub64/le-sequence sequence stream)))))))
         (t
          (ecase type
            (single-float (nibbles:write-ieee-single/le-sequence sequence stream))
            (double-float (nibbles:write-ieee-double/le-sequence sequence stream))))))
      (:big-endian
       (cond
         ((listp type)
          (destructuring-bind (type bit-size) type
            (ecase type
              (signed-byte
               (ecase bit-size
                 (8 (write-sequence sequence stream))
                 (16 (nibbles:write-sb16/be-sequence sequence stream))
                 (32 (nibbles:write-sb32/be-sequence sequence stream))
                 (64 (nibbles:write-sb64/be-sequence sequence stream))))
              (unsigned-byte
               (ecase bit-size
                 (8 (write-sequence sequence stream))
                 (16 (nibbles:write-ub16/be-sequence sequence stream))
                 (32 (nibbles:write-ub32/be-sequence sequence stream))
                 (64 (nibbles:write-ub64/be-sequence sequence stream)))))))
         (t
          (ecase type
            (single-float (nibbles:write-ieee-single/be-sequence sequence stream))
            (double-float (nibbles:write-ieee-double/be-sequence sequence stream))))))))
  nil)

(defmacro format-octets (stream &rest args)
  (a:once-only (stream)
    `(progn
       ,@(loop for arg = (loop while (typep (car args) '(or character string))
                               collect (string (pop args)) into strings
                               finally (return
                                         (if (plusp (length strings))
                                             (apply #'concatenate 'string strings)
                                             (pop args))))
               while arg
               collect
               (cond
                 ((stringp arg)
                  (if (eql 1 (length arg))
                      `(write-byte ,(char-code (char arg 0)) ,stream)
                      `(write-sequence ,(map 'vector #'char-code arg) ,stream)))
                 ((or (not (listp arg))
                      (not (keywordp (first arg))))
                  `(write-sequence (map 'vector #'char-code (princ-to-string ,arg)) ,stream))
                 ((eq :string (first arg))
                  (assert (null (nthcdr 2 arg)))
                  `(write-string (map 'vector #'char-code ,(second arg)) ,stream))
                 ((eq :sequence (first arg))
                  `(write-octet-sequence ,(second arg) ,stream))
                 (t (error "~@<Data specifier ~S is unrecognized.~:@>" arg)))))))

(eval-when (:compile-toplevel :load-toplevel :execute)
  (defun lisp-to-vtk-type (type)
    (let ((vtk-type (gethash type #.(a:alist-hash-table
                                     (let ((upgraded-fixnum-length
                                             (ash 1 (1+ (floor (log (integer-length
                                                                     most-positive-fixnum) 2))))))
                                       `((fixnum
                                          . ,(format nil "vtktypeint~A" upgraded-fixnum-length))
                                         (,(upgraded-array-element-type
                                            '(and fixnum unsigned-byte))
                                          . ,(format nil "vtktypeuint~A" upgraded-fixnum-length))
                                         ((signed-byte 8) . "vtktypeint8")
                                         ((signed-byte 16) . "vtktypeint16")
                                         ((signed-byte 32) . "vtktypeint32")
                                         ((signed-byte 64) . "vtktypeint64")
                                         ((unsigned-byte 8) . "vtktypeuint8")
                                         ((unsigned-byte 16) . "vtktypeuint16")
                                         ((unsigned-byte 32) . "vtktypeuint32")
                                         ((unsigned-byte 64) . "vtktypeuint64")
                                         (single-float . "float")
                                         (double-float . "double")))
                                     :test 'equal))))
      (when (null vtk-type)
        (error "~@<Serializing ~S data to VTK format is unsupported.~:@>" type))
      vtk-type)))

(declaim (ftype (function (mesh:triangle-mesh
                           (or stream pathname)
                           &key (:format (member :binary :text)))
                          (values null &optional))
                serialize-vtk))
(defun serialize-vtk (mesh output &key (format :binary))
  "Serialize MESH to OUTPUT in VTK format.
FORMAT can be :BINARY (the default) for binary VTK or :TEXT for
text (ASCII) VTK."
  (declare (optimize speed))
  (etypecase output
    (stream
     ;; F3D supports only vtktypeint64 for offsets and connectivity.
     ;; TODO Should I therefore use int32 for PLY?
     ;; Possibly; that's what meshio does.
     (let* ((points (mesh:points mesh))
            (cells (mesh:cells mesh))
            (num-points (floor (length points) 3))
            (num-cells (floor (length cells) 3))
            (*print-pretty* nil))
       (declare ((simple-array double-float (*)) points)
                ((simple-array array-index (*)) cells))
       (ecase format
         ;; FIXME!!!!!
         #+(or) (:binary
          (ensure-binary-stream output)
          (format-octets
           output
           "# vtk DataFile Version 5.1" #\Linefeed #\Linefeed
           "ASCII" #\Linefeed
           "DATASET UNSTRUCTURED_GRID" #\Linefeed
           "POINTS " num-points " double" #\Linefeed
           (:sequence points)
           "CELLS " (1+ num-cells) #\Space (length cells) #\Linefeed
           "OFFSETS vtktypeint64" #\Linefeed)
          (loop for offset by 3 below (length cells) do
            (format-octets output offset #\Linefeed))
          (format-octets
           output
           (length cells) #\Linefeed
           "CONNECTIVITY vtktypeint64" #\Linefeed
           (:sequence cells :columns 3)
           "CELL_TYPES " num-cells #\Linefeed)
          (loop repeat num-cells do
            (format-octets output #\5 #\Linefeed))
          (flet ((print-field-data (data element-header num-elements)
                   (let ((data-count (hash-table-count data)))
                     (when (plusp data-count)
                       (format-octets
                        output
                        (:string element-header) #\Space num-elements #\Linefeed
                        "FIELD FieldData " data-count #\Linefeed)
                       (loop for name being the hash-keys of data using (hash-value data) do
                         ;; FIXME Add error messages.
                         ;; The internal macro error messages are not
                         ;; that big of a deal.
                         ;; They are internal assertions that users
                         ;; should never trigger, so don't bother with
                         ;; good error messages.
                         ;; Just like etypecases.
                         ;; If it's compile-time detectable programmer
                         ;; error, leave it.
                         (assert (stringp name))
                         (assert (vectorp data))
                         (assert (<= (length data) num-elements))
                         ;; (format t "~S~%" name) ; WHAT IS THIS??
                         (format-octets
                          output
                          (:string name) " 1 " (length data) #\Space
                          (:string (lisp-to-vtk-type (array-element-type data))) #\Linefeed
                          (:sequence data)))))))
            (print-field-data (mesh:point-data mesh) "POINT_DATA" num-points)
            (print-field-data (mesh:cell-data mesh) "CELL_DATA" num-cells))
          (loop for j below (length points) do
            (locally (declare #+sbcl (sb-ext:muffle-conditions sb-ext:compiler-note))
              (nibbles:write-ieee-double/le (aref points j) output)))
          (loop for i below (length cells) by 3 do
            (write-byte 3 output)
            (nibbles:write-ub32/le-sequence cells output :start i :end (+ i 3))))
         (:text
          (ensure-character-stream output)
          (let ((*read-default-float-format* 'double-float))
            (format-chars
             output
             "# vtk DataFile Version 5.1" #\Linefeed #\Linefeed
             "ASCII" #\Linefeed
             "DATASET UNSTRUCTURED_GRID" #\Linefeed
             "POINTS " num-points " double" #\Linefeed
             (:sequence points :columns 3)
             "CELLS " (1+ num-cells) #\Space (length cells) #\Linefeed
             "OFFSETS vtktypeint64" #\Linefeed)
            (loop for offset by 3 below (length cells) do
              (format-chars output offset #\Linefeed))
            (format-chars
             output
             (length cells) #\Linefeed
             "CONNECTIVITY vtktypeint64" #\Linefeed
             (:sequence cells :columns 3)
             "CELL_TYPES " num-cells #\Linefeed)
            (loop repeat num-cells do
              (format-chars output #\5 #\Linefeed))
            (flet ((print-field-data (data element-header num-elements)
                     (let ((data-count (hash-table-count data)))
                       (when (plusp data-count)
                         (format-chars
                          output
                          (:string element-header) #\Space num-elements #\Linefeed
                          "FIELD FieldData " data-count #\Linefeed)
                         (loop for name being the hash-keys of data using (hash-value data) do
                           ;; FIXME Add error messages.
                           ;; The internal macro error messages are not
                           ;; that big of a deal.
                           ;; They are internal assertions that users
                           ;; should never trigger, so don't bother with
                           ;; good error messages.
                           ;; Just like etypecases.
                           ;; If it's compile-time detectable programmer
                           ;; error, leave it.
                           (assert (stringp name))
                           (assert (vectorp data))
                           (assert (<= (length data) num-elements))
                           (format-chars
                            output
                            (:string name) " 1 " (length data) #\Space
                            (:string (lisp-to-vtk-type (array-element-type data))) #\Linefeed
                            (:sequence data)))))))
              (print-field-data (mesh:point-data mesh) "POINT_DATA" num-points)
              (print-field-data (mesh:cell-data mesh) "CELL_DATA" num-cells)))))))
    (pathname
     (ecase format
       (:binary
        (uiop:with-output-file (output output :element-type '(unsigned-byte 8)
                                              :if-exists :supersede)
          (serialize-vtk mesh output :format format)))
       (:text
        (uiop:with-output-file (output output :element-type 'character
                                              :if-exists :supersede)
          (serialize-vtk mesh output :format format)))))))

;;; Hmm... I guess for the data, just do the same as nibbles, since that's what's going to be done...
;;; And plus, it's probably less common for that data.
#+(or)
(uiop:with-temporary-file (:stream stream :element-type '(unsigned-byte 8))
  (nibbles:write-sb16/le-sequence (make-array 3 :element-type '(unsigned-byte 7)
                                                :initial-contents '(1 2 3)) stream))

#+(or)
(serialize (deserialize #p"/tmp/bunny.obj") #p"/tmp/bunny9.vtk" :format :text)

;;;** Dispatchers

(declaim (ftype (function (mesh:triangle-mesh
                           (or stream pathname)
                           &key (:format (or (member :binary :text
                                                     :obj :off :ply :stl :vtk)
                                             list)))
                          (values null &optional))
                serialize))
(defun serialize (mesh output &key format)
  "Serialize MESH to OUTPUT.
FORMAT can be NIL (the default), :BINARY or :TEXT in which case OUTPUT
must be a pathname or file stream and the format is resolved from its
case-insensitive extension, or it can be one of the possibilities listed
below:

- OBJ (extension \".obj\"): :OBJ (only text), '(:OBJ :TEXT)
- OFF (extension \".off\"): :OFF (default text), '(:OFF :BINARY), '(:OFF :TEXT)
- PLY (extension \".ply\"): :PLY (default binary), '(:PLY :BINARY), '(:PLY :TEXT)
- STL (extension \".stl\"): :STL (default binary), '(:STL :BINARY), '(:STL :TEXT)
- VTK (extension \".vtk\"): :VTK (default binary), '(:VTK :BINARY), '(:VTK :TEXT)"
  (let ((format (etypecase format
                  ((member nil :binary :text)
                   ;; Cannot check for CL:FILE-STREAM type because
                   ;; CL:*STANDARD-OUTPUT* may be an unnamed one.
                   (cond ((null (ignore-errors (pathname output)))
                          (error "~@<Cannot detect mesh format from unnamed stream.~:@>"))
                         (t (let ((ext (string-downcase (pathname-type output))))
                              (cond ((equal ext "obj") `(:obj ,(or format :text)))
                                    ((equal ext "off") `(:off ,(or format :text)))
                                    ((equal ext "ply") `(:ply ,(or format :binary)))
                                    ((equal ext "stl") `(:stl ,(or format :binary)))
                                    ((equal ext "vtk") `(:vtk ,(or format :binary)))
                                    (t (error "~@<Extension of mesh ~S is unrecognized.~:@>"
                                              (namestring output))))))))
                  ((member :obj :off) `(,format :text))
                  ((member :ply :stl :vtk) `(,format :binary))
                  (t format))))
    (destructuring-bind (format &rest options) format
      (case format
        (:obj
         (unless (equal options '(:text))
           (error "~@<OBJ options ~S are unsupported.~:@>" options))
         (serialize-obj mesh output))
        (:off
         (unless (or (equal options '(:binary))
                     (equal options '(:text)))
           (error "~@<OFF options ~S are unsupported.~:@>" options))
         (serialize-off mesh output :format (first options)))
        (:ply
         (unless (or (equal options '(:binary))
                     (equal options '(:text)))
           (error "~@<PLY options ~S are unsupported.~:@>" options))
         (serialize-ply mesh output :format (first options)))
        (:stl
         (unless (or (equal options '(:binary))
                     (equal options '(:text)))
           (error "~@<STL options ~S are unsupported.~:@>" options))
         (serialize-stl mesh output :format (first options)))
        (:vtk
         (unless (or (equal options '(:binary))
                     (equal options '(:text)))
           (error "~@<VTK options ~S are unsupported.~:@>" options))
         (serialize-vtk mesh output :format (first options)))
        (t (error "~@<Mesh format ~S is unsupported.~:@>" format))))))

(declaim (ftype (function ((or stream pathname)
                           &key (:format (or null keyword)))
                          (values mesh:unstructured-mesh &optional))
                deserialize))
(defun deserialize (input &key format)
  "Deserialize a triangle mesh from INPUT.
FORMAT can be NIL (the default) in which case INPUT must be a pathname
or file stream and the format is resolved from its case-insensitive
extension, or one of the possibilities listed below:

- OBJ (extension \".obj\"): :OBJ
- OFF (extension \".off\"): :OFF
- PLY (extension \".ply\"): :PLY
- Quartet (extension \".tet\"): :QUARTET
- STL (extension \".stl\"): :STL"
  (let ((format (or format
                    ;; Cannot check for CL:FILE-STREAM type because
                    ;; CL:*STANDARD-INPUT* may be an unnamed one.
                    (cond ((null (ignore-errors (pathname input)))
                           (error "~@<Cannot detect mesh format from unnamed stream.~:@>"))
                          (t (let ((ext (string-downcase (pathname-type input))))
                               (cond ((equal ext "obj") :obj)
                                     ((equal ext "off") :off)
                                     ((equal ext "ply") :ply)
                                     ((equal ext "tet") :quartet)
                                     ((equal ext "stl") :stl)
                                     (t (error "~@<Extension of mesh ~S is unrecognized.~:@>"
                                               (namestring input))))))))))
    (case format
      (:obj (deserialize-obj input))
      (:off (deserialize-off input))
      (:ply (deserialize-ply input))
      (:quartet (deserialize-quartet input))
      (:stl (deserialize-stl input))
      (t (error "~@<Mesh format ~S is unsupported.~:@>" format)))))

;;;* Scratchpad

;;; The binary writing is almost instant.
;;; So that means the most time is taken when writing the ASCII.
;;; So I could still try dispatching on types, but it's probably not necessary.
#+(or)
(progn
  (uiop:run-program '("cesogen" "../../scratch/cesogen/bunny.stl"
                      "-s" "1"
                      "-o" "../../scratch/cesogen/bunny-hires.stl")
                    :error-output *error-output*)
  (uiop:run-program '("cp" "../../scratch/cesogen/bunny-hires.stl"
                      "../../scratch/cesogen/bunny-hires-binary.stl")
                    :error-output *error-output*)
  (uiop:run-program '("meshio" "a" "../../scratch/cesogen/bunny-hires.stl")
                    :error-output *error-output*)
  (uiop:run-program '("mv" "../../scratch/cesogen/bunny-hires.stl"
                      "../../scratch/cesogen/bunny-hires-ascii.stl")
                    :error-output *error-output*)

  (benchmark:with-timing (5)
    (deserialize-stl/text #p"../../scratch/cesogen/bunny-hires-ascii.stl"))
  (benchmark:with-timing (5)
    (deserialize-stl/binary #p"../../scratch/cesogen/bunny-hires-binary.stl"))

  (multiple-value-bind (cells points)
      (isorfgen/mesh-stream/stl::read-mesh/binary #p"../../scratch/cesogen/bunny-hires-binary.stl"
                                                  nil 'array-index 'double-float)
    (let ((mesh (cesogen/mesh:make-triangle-mesh points cells)))
      (uiop:with-temporary-file (:stream stream :prefix "cesogen-mesh-binary-" :suffix "" :type "stl" :keep t)
        (serialize-stl/binary mesh stream))))

  (multiple-value-bind (triangles points)
      (isorfgen/mesh-stream/stl::read-mesh/binary #p"../../scratch/cesogen/bunny-hires-binary.stl"
                                                  nil 'array-index 'double-float)
    (let ((mesh (cesogen/mesh:make-triangle-mesh points triangles)))
      (uiop:with-temporary-file (:stream stream :prefix "cesogen-mesh-text-" :suffix "" :type "stl" :keep t)
        (serialize-stl/text mesh stream))))

  (benchmark:with-timing (5)
    (isorfgen/mesh-stream/stl::read-mesh/ascii
     #p"../../scratch/cesogen/bunny-hires-ascii.stl" 'array-index 'double-float))
  (benchmark:with-timing (5)
    (isorfgen/mesh-stream/stl::read-mesh/binary
     #p"../../scratch/cesogen/bunny-hires-binary.stl" nil 'array-index 'double-float))

  (multiple-value-bind (triangles points)
      (isorfgen/mesh-stream/stl::read-mesh/binary #p"../../scratch/cesogen/bunny-hires-binary.stl"
                                                  nil 'array-index 'double-float)
    (let ((mesh (cesogen/mesh:make-triangle-mesh points triangles)))
      (uiop:with-temporary-file (:stream stream :prefix "cesogen-mesh-" :suffix "" :type "ply" :keep t)
        (serialize-ply mesh stream :format :text))))

  ;; FIXME Reading this as binary causes out of memory.
  ;; Because of interpreting the length?
  ;; Need to check if it's UTF-8 or not.
  (multiple-value-bind (triangles points)
      (isorfgen/mesh-stream/stl::read-mesh/ascii #p"../../scratch/cesogen/bunny.stl"
                                                 'array-index 'double-float)
    (let ((mesh (cesogen/mesh:make-triangle-mesh points triangles)))
      (uiop:with-temporary-file (:stream stream :prefix "cesogen-mesh-" :suffix "" :type "ply" :keep t)
        (serialize-ply mesh stream :format :binary))))

  ;; !!!! read/write-sequence ignore the element-type.
  ;; they just assume unsigned-byte 8.
  ;; write-byte basically is fine with any element-type.
  ;; but write-char no.
  (uiop:with-temporary-file (:stream stream :element-type '(unsigned-byte 8) :prefix "cesogen-lala-" :keep t)
    (write-byte 3 stream)
    (write-char #\Space stream))

  (time
   (multiple-value-bind (triangles points)
       (isorfgen/mesh-stream/stl::read-mesh/ascii #p"../../scratch/cesogen/bunny.stl"
                                                  'array-index 'double-float)
     (let ((mesh (cesogen/mesh:make-triangle-mesh points triangles)))
       (uiop:with-temporary-file (:pathname pathname :prefix "cesogen-mesh-" :suffix "" :type "msh" :keep t)
         (serialize-meshio mesh pathname :format :gmsh)))))

  (multiple-value-bind (triangles points)
      (isorfgen/mesh-stream/stl::read-mesh/binary #p"../../scratch/cesogen/bunny-hires-binary.stl"
                                                  nil 'array-index 'double-float)
    (let ((mesh (cesogen/mesh:make-triangle-mesh points triangles)))
      (time
       (uiop:with-temporary-file (:pathname pathname :prefix "cesogen-mesh-" :suffix "" :type "ply" :keep t)
         (serialize-meshio mesh pathname)))))

  (benchmark:with-timing (10)
    (deserialize-meshio #p"/tmp/cesogen-mesh-GW0QV22K.msh" :format :gmsh))
  (time
   (deserialize-meshio #p"/home/paul/polymtl/scratch/cesogen/bunny-hires-binary.stl"))
  (time
   (deserialize-stl #p"/home/paul/polymtl/scratch/cesogen/bunny-hires-binary.stl"))
  (uiop:with-input-file (stream #p"/home/paul/polymtl/scratch/cesogen/bunny-hires-ascii.stl")
    (time (deserialize-stl/text stream)))
  (time
   (isorfgen/mesh-stream/stl::read-mesh/ascii #p"/home/paul/polymtl/scratch/cesogen/bunny-hires-ascii.stl"
                                              'array-index 'double-float))

  (let ((mesh (deserialize-stl #p"/tmp/bunny.stl")))
    (serialize-ply mesh #p"/tmp/serialize.ply"))

  (uiop:with-input-file (stream #p"/tmp/serialize.ply")
    (let ((mesh (time (deserialize-ply stream))))
      (format t "~S~%~S~%" (points mesh) (triangles mesh))))

  ;; FIXME element-type ub8?
  (uiop:with-input-file (stream #p"/tmp/serialize-bin.ply")
    (let ((mesh (time (deserialize-ply stream))))
      (format t "~S~%~S~%" (points mesh) (triangles mesh))))

  ;; YAYYYYY
  (uiop:with-input-file (stream #p"/tmp/Armadillo.ply")
    (let ((mesh (time (deserialize-ply stream))))
      (serialize-stl mesh #p"/tmp/Armadillo.stl")))

  (serialize (deserialize #p"/tmp/Armadillo.ply") #p"/tmp/Armadillo.stl")

  (serialize (deserialize #p"/tmp/Armadillo.stl") #p"/tmp/arma.stl" :format :text)
  (serialize (deserialize #p"/tmp/Armadillo.stl") #p"/tmp/arma.obj")
  (serialize (deserialize #p"/tmp/Armadillo.stl") #p"/tmp/arma.off")
  (serialize (deserialize #p"/tmp/Armadillo.stl") #p"/tmp/arma.ply")

  (serialize (deserialize #p"/tmp/bunny.stl") #p"/tmp/bunny.obj")
  (serialize (deserialize #p"/tmp/bunny.stl") #p"/tmp/bunny.off")
  (serialize (deserialize #p"/tmp/bunny.obj") #p"/tmp/bunny.ply")

  (serialize (deserialize #p"/tmp/tmp.obj") #p"/tmp/tmp.off")
  (deserialize #p"/tmp/tmp.ply")
  (deserialize #p"/tmp/bunny.ply")
  (deserialize #p"/tmp/tmp.obj")

  (deserialize #p"/tmp/tmp.off")
  (deserialize #p"/tmp/bunny.off")

  (time (deserialize #p"/tmp/arma.stl"))
  (time (deserialize #p"/tmp/Armadillo.stl"))
  (benchmark:with-timing (10)
    (deserialize #p"/tmp/Armadillo.stl"))

  nil)

#+(or)
(deserialize #P"/home/paul/polymtl/external/quartet/out.tet")
