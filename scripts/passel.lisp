;;;; passel.lisp — Trivial CL package manager
;;;;
;;;; SPDX-FileCopyrightText: Copyright (c) 2022-2024 Paul A. Patience <paul@apatience.com>
;;;; SPDX-License-Identifier: MIT

;;;* Package definition
;;;
;;; This is Passel version 0.1.0.

(uiop:define-package #:cesogen/scripts/passel
  (:use #:common-lisp)
  ;; Avoid :LOCAL-NICKNAMES to support CL implementations with older ASDFs.
  #+sbcl (:import-from #:sb-posix)
  ;; Representation
  (:export ;; Generic functions
   #:name #:repository #:path #:url #:checksum #:reference #:value
   ;; Git reference classes
   #:git-reference #:git-commit #:git-branch #:git-tag
   ;; Source classes
   #:source #:vc-source #:forge-source #:git-source-mixin #:git-forge-source
   #:local-source #:http-source #:git-source
   #:github-source #:gitlab-source #:sourcehut-source)
  ;; Parsing
  (:export #:parse #:qlfile-client)
  ;; Fetching
  (:export #:fetch #:*curl-program* #:*tar-program* #:*unzip-program* #:*git-program*))
(in-package #:cesogen/scripts/passel)

;;;* Documentation
;;;
;;; This package is a trivial CL package manager, meant to aid in
;;; bootstrapping the dependencies of CL projects using only a CL
;;; implementation and commonly used utilities, e.g., curl(1) and
;;; git(1).
;;; Its purpose is to allow CL programs to be built without needing to
;;; install CL dependencies via Quicklisp or a system package manager.
;;;
;;; Passel's only CL dependencies are ASDF/UIOP but in the future it may
;;; use other libraries, when they are available, to provide optional
;;; features.
;;; It relies at runtime on curl(1), tar(1) and unzip(1) for HTTP,
;;; GitHub, GitLab and SourceHut sources, and on git(1) for Git sources.
;;;
;;; Passel is currently intended to be installed locally into a project,
;;; along with the passel-fetch.lisp script which provides a CLI
;;; interface for the fetching part, e.g., at contrib/passel.lisp and
;;; scripts/passel-fetch.lisp.
;;;
;;; Passel is currently under active development and its API is
;;; unstable, but it follows Semantic Versioning [1] so breaking changes
;;; will be indicated by an appropriate bump in version number.
;;; Anyway, installing it locally should mitigate problems caused by API
;;; changes.
;;;
;;; For now Passel supports a subset of the qlfile format [2] for
;;; specifying dependencies, with some extensions, but it must be
;;; created manually.
;;; Eventually Passel will be able to generate lists of transitive
;;; dependencies automatically.
;;; It will also gain a standalone repository which will be a more
;;; convenient source of documentation and updates.
;;;
;;; [1]: https://semver.org/spec/v2.0.0.html
;;; [2]: https://github.com/fukamachi/qlot#qlfile-syntax

;;;* Implementation
;;;** General helpers

;;; This function is safe on Clasp, ECL and SBCL, and on CCL if it has
;;; CCL::%MKDIR (it should, but it is unexported and so may eventually
;;; disappear).
;;; Otherwise it relies on ENSURE-DIRECTORIES-EXIST, which means the
;;; following: it is safe only if ENSURE-DIRECTORIES-EXIST has no race
;;; conditions; the MODE argument is ignored except on CCL; and it will
;;; undesirably create any inexistent parents.
;;;
;;; For example, SBCL's implementation of ENSURE-DIRECTORIES-EXIST has
;;; race conditions: it does not check the return value of
;;; SB-UNIX:UNIX-MKDIR, instead calling SB-IMPL::NATIVE-FILE-KIND on the
;;; namestring, so if SB-UNIX:UNIX-MKDIR were invoked on a namestring
;;; which exists as a file on the filesystem, an attacker could replace
;;; the file with a directory with desired permissions before
;;; SB-IMPL::NATIVE-FILE-KIND is called.
(declaim (inline mkdir))
(defun mkdir (pathname mode)
  #-(or ccl clasp ecl sbcl)
  (declare (ignore mode))
  #+ccl
  #.(if (null (uiop:find-symbol* '#:%mkdir '#:ccl nil))
        '(multiple-value-bind (pathname created) (ensure-directories-exist
                                                  pathname :mode mode)
          (unless created
            (error 'file-error :pathname pathname)))
        '(unless (zerop (ccl::%mkdir (uiop:native-namestring pathname) mode))
          (error 'file-error :pathname pathname)))
  #+(or clasp ecl)
  (si:mkdir (uiop:native-namestring pathname) mode)
  #+sbcl
  (handler-case (sb-posix:mkdir pathname mode)
    (sb-posix:syscall-error ()
      (error 'file-error :pathname pathname)))
  #-(or ccl clasp ecl sbcl)
  (multiple-value-bind (pathname created) (ensure-directories-exist pathname)
    (unless created
      (error 'file-error :pathname pathname)))
  pathname)

(defun create-directory (pathname &key (if-exists :error) (mode #o777))
  (handler-case (mkdir pathname mode)
    (file-error (e)
      (ecase if-exists
        ((nil) (return-from create-directory (values pathname nil)))
        (:supersede
         ;; Race condition, but errors will be signaled appropriately,
         ;; so it is safe.
         (uiop:delete-directory-tree pathname :validate t :if-does-not-exist :ignore)
         (mkdir pathname mode))
        (:error (error e)))))
  (values pathname t))

;;; OSICAT-POSIX:MKDTEMP would be ideal, but requires a C compiler and
;;; is unsupported on Windows.
;;; SB-POSIX:MKDTEMP is also unsupported on Windows.
;;;
;;; If MKDIR has a race condition (see its comment), this should still
;;; be safe to use if UIOP:*TEMPORARY-DIRECTORY* or one of its parents
;;; has mode #o700 or the sticky bit set.
;;; This function is called only from FETCH-TARBALL and FETCH-ZIPBALL,
;;; so as long as OUTPUT-DIRECTORY satisfies the above requirement,
;;; e.g., by being inside the user's home directory, it should be safe
;;; even with the race condition.
;;;
;;; This function creates a new directory within
;;; UIOP:*TEMPORARY-DIRECTORY*, which must already exist.
(defun call-with-temporary-directory (thunk)
  (loop for directory = (uiop:merge-pathnames*
                         (uiop:parse-native-namestring
                          ;; Same pattern as org.shirakumo.filesystem-utils.
                          (format nil "~36R-~36R/"
                                  (get-universal-time) (random (ldb (byte 64 0) -1))))
                         uiop:*temporary-directory*)
        repeat 10000
        until (nth-value 1 (create-directory directory :if-exists nil :mode #o700))
        finally (unwind-protect (funcall thunk directory)
                  (uiop:delete-directory-tree
                   directory :validate t :if-does-not-exist :ignore))))

(defmacro with-temporary-directory ((directory) &body body)
  (let ((thunk (gensym (string 'thunk))))
    `(flet ((,thunk (,directory) ,@body))
       (declare (dynamic-extent #',thunk))
       (call-with-temporary-directory #',thunk))))

;;;** Generic functions

(defgeneric name (source)
  (:documentation "Return the name of the source."))

(defgeneric repository (source)
  (:documentation "Return the repository of the source."))

(defgeneric path (source)
  (:documentation "Return the path of the source."))

(defgeneric url (source)
  (:documentation "Return the URL of the source."))

(defgeneric checksum (source)
  (:documentation "Return the checksum of the source."))

(defgeneric reference (source)
  (:documentation "Return the reference of the source."))

(defgeneric value (reference)
  (:documentation "Return the value of the reference."))

;;; Unexported helper
(defgeneric reference-type (reference)
  (:documentation "Return the canonical name for the reference's type."))

;;;** Git reference class hierarchy

(defclass git-reference ()
  ((%value
    :initarg :value
    :reader value
    :type string
    :documentation "Value of the reference."))
  (:default-initargs
   :value (error "VALUE is required."))
  (:documentation "Abstract Git reference."))

(defmethod print-object ((reference git-reference) stream)
  "Print REFERENCE to STREAM."
  (print-unreadable-object (reference stream :type t)
    (format stream "~S" (value reference))))

(defclass git-commit (git-reference) ()
  (:documentation "Git commit."))

(defmethod reference-type ((reference git-commit))
  :commit)

(defclass git-branch (git-reference) ()
  (:documentation "Git branch."))

(defmethod reference-type ((reference git-branch))
  :branch)

(defclass git-tag (git-reference) ()
  (:documentation "Git tag."))

(defmethod reference-type ((reference git-tag))
  :tag)

;;;** Source class hierarchy
;;;
;;; TODO: %PATH or %PATHNAME or %DIRECTORY for local sources?
;;; TODO: Move %NAME, %URL into non-forge-source class with better name.
;;; TODO: Make HTTP source checksum into a class.

(defclass source () ()
  (:documentation "Abstract source class."))

(defclass vc-source (source)
  ((%name
    :initarg :name
    :reader name
    :type string
    :documentation "Name of the source.")
   (%url
    :initarg :url
    :reader url
    :type string
    :documentation "URL of the source."))
  (:default-initargs
   :name (error "NAME is required.")
   :url (error "URL is required."))
  (:documentation "Abstract version control source."))

(defclass forge-source (source)
  ((%repository
    :initarg :repository
    :reader repository
    :type string
    :documentation "Repository of the source.
May be a full URL for self-hosted forges."))
  (:default-initargs
   :repository (error "REPOSITORY is required."))
  (:documentation "Abstract forge source."))

(defun canonical-forge-p (source &optional (repository (repository source)))
  ;; Rudimentary validation
  (not (or (uiop:string-prefix-p "https://" repository)
           (uiop:string-prefix-p "git://" repository))))

(defun check-canonical-forge (source)
  (unless (canonical-forge-p source)
    (error "~@<~S does not allow custom URLs.~:@>" (type-of source))))

(defmethod name ((source forge-source))
  (let* ((repository (repository source))
         (slash (position #\/ repository :from-end t)))
    (if (null slash) repository (subseq repository (1+ slash)))))

(defclass git-source-mixin ()
  ((%reference
    :initarg :reference
    :reader reference
    :type (or null git-reference)
    :documentation "Reference of the source."))
  (:default-initargs
   :reference nil)
  (:documentation "Mixin class for Git sources."))

(defclass git-forge-source (forge-source git-source-mixin) ()
  (:documentation "Abstract Git forge source."))

(defmethod print-object ((source git-forge-source) stream)
  "Print SOURCE to STREAM."
  (print-unreadable-object (source stream :type t)
    (let ((repository (repository source))
          (reference (reference source)))
      (if (null reference)
          (format stream "~S" repository)
          (format stream "~@<~S ~S ~S~:@>" repository
                  (reference-type reference) (value reference))))))

(defclass local-source (source)
  ((%name
    :initarg :name
    :reader name
    :type string
    :documentation "Name of the source.")
   (%path
    :initarg :path
    :reader path
    :type pathname
    :documentation "Path of the source."))
  (:default-initargs
   :name (error "NAME is required.")
   :path (error "PATH is required."))
  (:documentation "Local source."))

(defmethod print-object ((source local-source) stream)
  "Print SOURCE to STREAM."
  (print-unreadable-object (source stream :type t)
    (format stream "~@<~S ~S~:@>" (name source) (path source))))

(defclass http-source (source)
  ((%name
    :initarg :name
    :reader name
    :type string
    :documentation "Name of the source.")
   (%url
    :initarg :url
    :reader url
    :type string
    :documentation "URL of the source.")
   (%checksum                           ; MD5 for now
    :initarg :checksum
    :reader checksum
    :type (or null string)
    :documentation "Checksum of the source."))
  (:default-initargs
   :name (error "NAME is required.")
   :url (error "URL is required.")
   :checksum nil)
  (:documentation "HTTP source."))

(defmethod print-object ((source http-source) stream)
  "Print SOURCE to STREAM."
  (print-unreadable-object (source stream :type t)
    (format stream "~@<~S ~S~:@>" (name source) (url source))))

(defclass git-source (vc-source git-source-mixin) ()
  (:documentation "Git source."))

(defmethod print-object ((source git-source) stream)
  "Print SOURCE to STREAM."
  (print-unreadable-object (source stream :type t)
    (let ((name (name source))
          (url (url source))
          (reference (reference source)))
      (if (null reference)
          (format stream "~@<~S ~S~:@>" name url)
          (format stream "~@<~S ~S ~S ~S~:@>" name url
                  (reference-type reference) (value reference))))))

(defclass github-source (git-forge-source) ()
  (:documentation "GitHub source."))

(defmethod initialize-instance :after ((source github-source) &key)
  (check-canonical-forge source))

(defmethod url ((source github-source))
  (concatenate 'string "https://github.com/" (repository source)))

(defclass gitlab-source (git-forge-source) ()
  (:documentation "GitLab source.
Allows custom URLs."))

(defmethod url ((source gitlab-source))
  (let ((repository (repository source)))
    (if (canonical-forge-p source repository)
        (concatenate 'string "https://gitlab.com/" repository)
        repository)))

(defclass sourcehut-source (git-forge-source) ()
  (:documentation "SourceHut source."))

(defmethod initialize-instance :after ((source sourcehut-source) &key)
  (check-canonical-forge source))

(defmethod url ((source sourcehut-source))
  (concatenate 'string "https://git.sr.ht/~" (repository source)))

;;;** Parsing qlfiles
;;;
;;; TODO: Parse it like mesh formats in Cesogen.
;;; Just takes one helper function.

(defclass qlfile-client () ()
  (:documentation "Client class for qlfiles."))

(defgeneric parse (client input)
  (:documentation "Parse INPUT according to CLIENT."))

;; TODO Improve; parse-error? provide line separately?
(define-condition qlfile-error (simple-error)
  ((format-control :initarg :format-control)
   (format-args :initarg :format-args))
  (:default-initargs
   :format-control ""
   :format-args nil)
  (:report (lambda (c s)
             (with-slots (format-control format-args) c
               (apply #'format s format-control format-args)))))

(defun qlfile-parse-error (format-control &rest format-args)
  (error 'qlfile-error :format-control format-control
                       :format-args format-args))

;; Local paths, as an extension to Qlot's qlfile format, are stripped of
;; leading and trailing whitespace, but otherwise may contain anything
;; other than CR and LF.
;; ~/ is handled at fetch time, and otherwise it parses native
;; namestrings.
(defun parse-qlfile (input input-name)
  (let* ((index 0)
         (length (length input))
         (line 1)
         (in-comment-p nil))
    (labels ((input= (string input-start)
               (string= string input :start2 input-start :end2 index))
             (ninput-string (start)
               (make-array (- index start) :element-type 'character
                                           :displaced-to input
                                           :displaced-index-offset start))
             (peek () (if (< index length) (char input index) nil))
             (peek-n (n) (prog2 (incf index n) (peek) (decf index n)))
             (eofp () (>= index length))
             (advance () (if (< index length) (incf index) nil))
             (retreat () (if (plusp index) (decf index) nil))
             (consume (&optional char)
               (if (and (< index length)
                        (eql char (char input index)))
                   (prog1 char (incf index))
                   nil))
             (raw-eol-p (char)
               (case char
                 (#.(remove-duplicates '(#\Return #\Linefeed #\Newline)) t)
                 (t nil)))
             ;; When CR, consumes next character.
             ;;
             ;; TODO: Hmm, we seem to assume it is Newline is Linefeed.
             ;; I guess if we pass string we can get Linefeed directly.
             ;; bah, we only really test on SBCL.
             (%eolp (char)
               (cond ((not (raw-eol-p char)) nil)
                     ((eql char #\Return)
                      (when (null (consume #\Linefeed))
                        (error "~@<Missing LF in CRLF newline at line ~A of ~S.~:@>"
                               line input-name))
                      t)
                     (t t)))
             ;; %INLINE-WHITESPACE-P and %WHITESPACEP are meant to
             ;; be called repeatedly in a loop until they return NIL.
             (%inline-whitespace-p (char)
               (cond ((or (eql char #\Space) (eql char #\Tab)) t)
                     ((%eolp char) (setf in-comment-p nil) nil)
                     (in-comment-p t)
                     ((eql char #\#) (setf in-comment-p t) t)
                     (t nil)))
             (skip-inline-whitespace ()
               (loop while (%inline-whitespace-p (peek)) do (advance)))
             ;; %WHITESPACEP is an inlined %INLINE-WHITESPACE-P,
             ;; adjusted to accept newlines, to be more efficient.
             ;; It also increments LINE.
             ;; Normally %INLINE-WHITESPACE-P is followed by calls
             ;; to %WHITESPACEP, so the line cannot be incremented
             ;; there.
             (%whitespacep (char)
               (cond ((or (eql char #\Space) (eql char #\Tab)) t)
                     ((%eolp char) (incf line) (setf in-comment-p nil) t)
                     (in-comment-p t)
                     ((eql char #\#) (setf in-comment-p t) t)
                     (t nil)))
             (skip-whitespace ()
               (loop while (%whitespacep (peek)) do (advance)))
             (trailingp () (not (or (raw-eol-p (peek)) (eofp))))
             ;; Returns the start of the field if present.
             ;; If WHAT is provided, the field is required.
             ;; Does not advance past EOL.
             ;;
             ;; TODO Add pathname to errors?
             ;; NOTE The code deletion is just because this function is inlined.
             ;; field/ slash to suggest that it is named like (field) but with variants.
             ;; field-position might suggest non-modifying.
             (field/position (&optional what)
               (skip-inline-whitespace)
               (let ((start index))
                 (loop for char = (peek) while char until (%whitespacep char) do (advance))
                 (cond ((< start index) start)
                       ((null what) nil)
                       (t (qlfile-parse-error "missing ~A on line ~A" what line)))))
             (field/string (&optional what)
               (let ((start (field/position what)))
                 (if (null start) nil
                     (subseq input start index))))
             (name () (field/string "name"))
             (repository () (field/string "repository"))
             (url () (field/string "URL"))
             ;; Qlot splits source lines on spaces, after removing tabs,
             ;; CR, LF.
             ;; Spaces in paths are disallowed.
             (path ()
               (skip-inline-whitespace)
               (let ((start index))
                 (loop for char = (peek)
                       while char
                       until (or (%eolp char) (eql char #\#))
                       do (advance))
                 (loop while (> index start)
                       for char = (peek-n -1)
                       while (%inline-whitespace-p char)
                       do (retreat))
                 (unless (< start index)
                   (qlfile-parse-error "missing path on line ~A" line))
                 ;; AHA, maybe it handles it specially, the '~/'.
                 ;; Ah, actually, it is ASDF which does.
                 ;; Qlot just adds the path to CL_SOURCE_REGISTRY.
                 ;;
                 ;; TODO: Allow (:home string) as local paths.
                 ;; Or allow the string to follow?
                 (prog1 (uiop:merge-pathnames*
                         (uiop:ensure-directory-pathname
                          (uiop:parse-native-namestring (subseq input start index))))
                   (skip-inline-whitespace))))
             (checksum () (field/string))
             (reference-type ()
               (let ((start (field/position)))
                 (cond ((null start) nil)
                       ((input= ":ref" start) 'git-commit)
                       ((input= ":branch" start) 'git-branch)
                       ((input= ":tag" start) 'git-tag)
                       (t (qlfile-parse-error
                           "~@<Git reference type ~S is unrecognized on line ~A.~:@>"
                           (ninput-string start) line)))))
             (reference ()
               (let ((type (reference-type)))
                 (if (null type) nil
                     (make-instance type :value (field/string "reference value")))))
             (source-type ()
               (let ((start (field/position "source type")))
                 (cond ((input= "local" start) 'local-source)
                       ((input= "http" start) 'http-source)
                       ((input= "git" start) 'git-source)
                       ((input= "github" start) 'github-source)
                       ;; Extensions to qlfile format.
                       ((input= "gitlab" start) 'gitlab-source)
                       ((input= "sourcehut" start) 'sourcehut-source)
                       (t (qlfile-parse-error "unknown source ~S on line ~A"
                                              (ninput-string start) line)))))
             (source ()
               (prog1 (let ((type (source-type)))
                        (ecase type
                          (local-source
                           (make-instance type :name (name) :path (path)))
                          (http-source
                           (make-instance type :name (name) :url (url) :checksum (checksum)))
                          (git-source
                           (make-instance type :name (name) :url (url) :reference (reference)))
                          ((github-source gitlab-source sourcehut-source)
                           (make-instance type :repository (repository) :reference (reference)))))
                 (when (trailingp)
                   (error "~@<Trailing material on line ~A.~:@>" line)))))
      (declare (inline field/position field/string source-type name))
      (loop initially (skip-whitespace)
            until (eofp)
            collect (source)
            do (skip-whitespace)))))

(defmethod parse ((client qlfile-client) (string string))
  (parse-qlfile string "<string>"))

(defmethod parse ((client qlfile-client) (stream stream))
  (parse-qlfile (uiop:slurp-stream-string stream)
                (or (ignore-errors (namestring stream)) stream)))

(defmethod parse ((client qlfile-client) (pathname pathname))
  (uiop:with-input-file (stream pathname :element-type 'character)
    (parse-qlfile (uiop:slurp-stream-string stream) pathname)))

;;;** Fetching dependencies
;;;
;;; A client argument could be added to choose whether to download from
;;; HTTP via curl or Dexador, and from Git via Git or some Common Lisp
;;; library implementing Git.
;;;
;;; A future PASSEL:UPDATE function could fetch the latest revision of a
;;; Git branch, git reset a locally modified repository, refetch a
;;; locally modified tarball, etc.
;;;
;;; TODO: Provide *CURL-OPTIONS* and similar for the others to allow
;;; providing --verbose and such?
;;; TODO: Add support for rsync on Unix-likes and robocopy on Windows
;;; for local sources.
;;; But how should rsync being possibly available on Windows be handled?
;;;
;;; Maybe IF-EXISTS's NIL should be :SKIP, like UIOP's :IGNORE.

(defvar *curl-program* "curl"
  "Name of or path to the `curl` program.")

(defvar *tar-program* "tar"
  "Name of or path to the `tar` program.")

(defvar *unzip-program* "unzip"
  "Name of or path to the `unzip` program.")

(defvar *git-program* "git"
  "Name of or path to the `git` program.")

;;; rsync would probably be something like:
;;;
;;;   rsync -av --exclude='.*' --delete --delete-excluded DIRECTORY ext

(defgeneric fetch (source output-directory &key &allow-other-keys)
  (:documentation "Fetch SOURCE into OUTPUT-DIRECTORY, extracting it if necessary."))

(defmethod fetch ((sources list) output-directory &rest args &key)
  (loop for source in sources do
    (apply #'fetch source output-directory args)))

(defmethod fetch ((source source) output-directory &key)
  (declare (ignore output-directory))
  (error "~@<Cannot fetch sources of type ~S.~:@>" (type-of source)))

;;; FreeBSD tar [1] (which seems to be the same as NetBSD tar [2])
;;; supports the most compression formats, e.g., even zip.
;;; GNU tar [3] supports lzip, which FreeBSD tar seems not to.
;;; OpenBSD tar [4] is unable to automatically detect the compression
;;; format, unlike the others.
;;;
;;; In order to remain as portable as possible, the compression options
;;; supported by OpenBSD tar are provided in the call to
;;; UIOP:RUN-PROGRAM, so that the most common archive format, .tar.gz,
;;; is supported everywhere without any configuration.
;;; For additional formats, OpenBSD users should fall back to another
;;; tar implementation via *TAR-PROGRAM*.
;;;
;;; For now the list of recognized extensions includes only those
;;; recognized by GNU tar [5], and .zip.
;;; The additional compression formats supported by FreeBSD tar are
;;; excluded because it is more usual to install GNU tar on systems that
;;; do not have it than the other way around.
;;;
;;; [1]: https://man.freebsd.org/cgi/man.cgi?query=tar&sektion=1
;;; [2]: https://man.netbsd.org/tar.1
;;; [3]: https://www.gnu.org/software/tar/manual/tar.html
;;; [4]: https://man.openbsd.org/tar.1
;;; [5]: https://www.gnu.org/software/tar/manual/html_node/gzip.html#auto_002dcompress
(defun fetch-archive (source output-directory &key format (if-exists :error)
                                               extra-unarchiver-options)
  (let ((url (url source)))
    (multiple-value-bind (format compression-option)
        (cond ((not (null format))
               (assert (typep format '(member :tar :zip)))
               (values format nil))
              ((uiop:string-suffix-p url ".tar.gz") (values :tar "-z"))
              ((uiop:string-suffix-p url ".tgz") (values :tar "-z"))
              ((uiop:string-suffix-p url ".taz") (values :tar "-z"))
              ((uiop:string-suffix-p url ".tar.Z") (values :tar "-Z"))
              ((uiop:string-suffix-p url ".taZ") (values :tar "-Z"))
              ((uiop:string-suffix-p url ".tar.bz2") (values :tar "-j"))
              ((uiop:string-suffix-p url ".tz2") (values :tar "-j"))
              ((uiop:string-suffix-p url ".tbz2") (values :tar "-j"))
              ((uiop:string-suffix-p url ".tbz") (values :tar "-j"))
              ((uiop:string-suffix-p url ".tar.lz") (values :tar nil))
              ((uiop:string-suffix-p url ".tar.lzma") (values :tar nil))
              ((uiop:string-suffix-p url ".tlz") (values :tar nil))
              ((uiop:string-suffix-p url ".tar.lzo") (values :tar nil))
              ((uiop:string-suffix-p url ".tar.xz") (values :tar nil))
              ((uiop:string-suffix-p url ".tar.zst") (values :tar nil))
              ((uiop:string-suffix-p url ".tzst") (values :tar nil))
              ((uiop:string-suffix-p url ".zip") (values :zip nil))
              (t (error "~@<Extension of ~S is unrecognized.~:@>" (file-namestring url))))
      (uiop:with-current-directory (output-directory)
        (multiple-value-bind (source-directory created)
            (create-directory (uiop:merge-pathnames* ; for better error messages
                               (uiop:ensure-directory-pathname (name source)))
                              :if-exists if-exists :mode #o755)
          (when (and (null if-exists) (not created))
            (return-from fetch-archive nil))
          (let ((uiop:*temporary-directory* *default-pathname-defaults*))
            (with-temporary-directory (directory)
              (uiop:with-current-directory (directory)
                (uiop:with-temporary-file (:stream stream :pathname pathname
                                           :directory directory
                                           :element-type '(unsigned-byte 8))
                  ;; UIOP:LAUNCH-PROGRAM is impractical because unzip
                  ;; cannot extract from stdin, and although tar can,
                  ;; bsdtar on Windows fails to extract toplevel files
                  ;; (not directories) in zip archives from stdin.
                  (uiop:run-program
                   (list *curl-program* "-L" "--no-progress-meter" url)
                   :output (list stream :element-type '(unsigned-byte 8))
                   :error-output *error-output*)
                  :close-stream
                  (cond
                    ((or (eq format :tar)
                         (and (eq format :zip)
                              ;; Tar takes precedence.
                              ;; Maybe generalizable by setting
                              ;; *UNZIP-PROGRAM* to '(:tar TAR-PROGRAM).
                              (equal *tar-program* *unzip-program*)))
                     ;; bsdtar on Windows fails to extract symlinks,
                     ;; but extracts everything else.
                     ;; Unfortunately, the ASDF repository has a symlink,
                     ;; but upgrading ASDF on SBCL on Windows from
                     ;; the extracted tarball seems to succeed,
                     ;; since afterwards UIOP:DEFINE-PACKAGE supports
                     ;; local-nicknames.
                     (handler-bind (#+(or win32 windows) ; TRIVIAL-FEATURES unavailable
                                    (uiop:subprocess-error #'continue))
                       (uiop:run-program
                        (append (list *tar-program* "-xf"
                                      (uiop:native-namestring pathname))
                                (if (null compression-option) nil
                                    (list compression-option))
                                extra-unarchiver-options)
                        :error-output *error-output*)))
                    ((eq format :zip)
                     (uiop:run-program
                      (append (list *unzip-program*)
                              extra-unarchiver-options ; risky positioning
                              (list (uiop:native-namestring pathname)))
                      :error-output *error-output*))
                    (t (assert nil))))
                (let ((contents (uiop:directory* (make-pathname :name :wild :type :wild))))
                  (unless (endp contents)
                    (when (and (endp (rest contents))
                               (uiop:directory-pathname-p (first contents)))
                      (setf directory (first contents)
                            contents (uiop:directory*
                                      (uiop:merge-pathnames*
                                       (make-pathname :name :wild :type :wild)
                                       directory))))
                    (loop for old in contents
                          for new = (uiop:merge-pathnames*
                                     (uiop:enough-pathname old directory)
                                     source-directory)
                          do (rename-file old new)))))))))))
  t)

;;; Hardcoded to Git for now.
;;; Could add VC-TYPE keyword argument, with either :git or 'git-source, etc.
;;;
;;; The .git repository is deleted to be consistent with fetched archives.
(defun fetch-latest-repository (source output-directory &key (if-exists :error))
  (uiop:with-current-directory (output-directory)
    (multiple-value-bind (source-directory created)
        (create-directory (uiop:merge-pathnames* ; for better error messages
                           (uiop:ensure-directory-pathname (name source)))
                          :if-exists if-exists :mode #o755)
      (when (and (null if-exists) (not created))
        (return-from fetch-latest-repository nil))
      (uiop:with-current-directory (source-directory)
        (uiop:run-program (list *git-program* "clone" "-q" "--depth=1" (url source) ".")
                          :error-output *error-output*)
        (uiop:delete-directory-tree ".git/" :validate t :if-does-not-exist :ignore))))
  t)

(defmethod fetch ((source http-source) (output-directory pathname) &key (if-exists :error))
  (fetch-archive source output-directory :if-exists if-exists))

(defmethod fetch ((source git-source) (output-directory pathname) &key (if-exists :error))
  (uiop:with-current-directory (output-directory)
    (multiple-value-bind (source-directory created)
        (create-directory (uiop:merge-pathnames* ; for better error messages
                           (uiop:ensure-directory-pathname (name source)))
                          :if-exists if-exists :mode #o755)
      (when (and (null if-exists) (not created))
        (return-from fetch nil))
      (uiop:with-current-directory (source-directory)
        (let ((url (url source))
              (reference (reference source)))
          (etypecase reference
            (null
             (uiop:run-program (list *git-program* "clone" "-q" "--depth=1" url ".")
                               :error-output *error-output*))
            (git-commit
             (uiop:run-program (list *git-program* "clone" "-q" url ".")
                               :error-output *error-output*)
             (uiop:run-program (list *git-program* "checkout" "-q" (value reference))
                               :error-output *error-output*))
            ((or git-branch git-tag)
             (uiop:run-program
              (list *git-program* "clone" "-qb" (value reference) "--depth=1" url ".")
              :error-output *error-output*)))))))
  t)

(defmethod fetch ((source github-source) (output-directory pathname) &key (if-exists :error))
  (fetch-archive
   (make-instance 'http-source
                  :name (name source)
                  :url (let ((reference (reference source)))
                         (if (null reference)
                             (concatenate 'string "https://api.github.com/repos/"
                                          (repository source) "/tarball")
                             (concatenate 'string (url source) "/archive/"
                                          (etypecase reference
                                            (git-commit nil)
                                            (git-branch "refs/heads/")
                                            (git-tag "refs/tags/"))
                                          (value reference) ".tar.gz"))))
   output-directory
   :format :tar
   :if-exists if-exists
   :extra-unarchiver-options '("-z")))

(defmethod fetch ((source gitlab-source) (output-directory pathname) &key (if-exists :error))
  (let ((reference (reference source)))
    (if (null reference)
        (fetch-latest-repository source output-directory :if-exists if-exists)
        (fetch (let ((name (name source))
                     (ref (value reference)))
                 (make-instance 'http-source
                                :name name
                                :url (concatenate 'string (url source) "/-/archive/"
                                                  ref "/" name "-" ref ".tar.gz")))
               output-directory :if-exists if-exists))))

(defmethod fetch ((source sourcehut-source) (output-directory pathname) &key (if-exists :error))
  (let ((reference (reference source)))
    (if (null reference)
        (fetch-latest-repository source output-directory :if-exists if-exists)
        (fetch (make-instance 'http-source
                              :name (name source)
                              :url (concatenate 'string (url source) "/archive/"
                                                (value reference) ".tar.gz"))
               output-directory :if-exists if-exists))))

;;;* Future
;;;
;;;
;;;* Scratch
;;;
;;; Future:
;;; - Add REFERENCE-URL or ARCHIVE-URL generic function for forges.
;;;
;;; TODO: Review qlfile parsing. That is all that is left.
;;; TODO: Fetch from ql and ul? Is the HTTP fetching trivial?
;;; The sources are here.
;;; I don't need it for now, so I will not, but keep in mind.
;;; https://beta.quicklisp.org/dist/quicklisp/2023-10-21/releases.txt
;;; Also, all deps are here: https://beta.quicklisp.org/dist/quicklisp/2023-10-21/systems.txt
;;; Could maybe use that to source the info rather than Guix, or in addition to.
;;; TODO: Return the absolute pathname if fetched? Or just t? User can know the absolute pathname
;;; anyway.
;;;
;;; TODO: Use uiop:native-namestring here?
;;; TODO: checksum should actually be a type, probably. like md5-checksum.

;;; Hmm, so here it seems to make more sense to require :supersede.
;;; But then why do other cases no?
;;; I suppose git by itself errors out.
;;; But >asdf does not if asdf exists.
;;; Overwriting a whole directory is more dangerous I suppose.
;;;
;;; TODO: Error of directory, print as pathname or namestring? Also in other situations...
;;;
;;; Then ideally, would be able to continue downloading anyway, so need
;;; to ignore the errors, no?
;;; Or rather, print and continue.
;;; Handler-bind?
;;; No I do it from the top-level.

#+(or)
(progn
  (make-instance 'git-source :name "obby" :url "https://asdf" :reference (make-instance 'git-branch :value "hello"))
  (make-instance 'github-source :repository "https://obby"
                               :reference (make-instance 'git-branch :value "hello"))
  (make-instance 'gitlab-source :repository "https://gitlab.common-lisp.net/asdf/asdf")
  (url (make-instance 'gitlab-source :repository "asdf/asdf"))
  (fetch (make-instance 'github-source :repository "obby" :reference (make-instance 'git-branch :value "hello"))
         nil)
  (name (make-instance 'github-source :repository "user/obby" :reference (make-instance 'git-branch :value "hello")))
  (url (make-instance 'github-source :repository "user/obby" :reference (make-instance 'git-branch :value "hello")))

  (fetch (make-instance 'git-source :name "qlot" :url "https://github.com/fukamachi/qlot")
         #p"/tmp")
  (fetch (make-instance 'github-source :repository "fukamachi/qlot")
         #p"/tmp")

  (fetch (make-instance 'http-source
                        :name "html-encode"
                        :url "http://beta.quicklisp.org/archive/html-encode/2010-10-06/html-encode-1.2.tgz")
         #P"/tmp/testing/")
  (let ((*unzip-program* "tar"))
    (fetch (make-instance 'http-source
                          :name "html-encode"
                          :url "https://github.com/fukamachi/qlot/archive/refs/tags/1.4.0.zip")
           #P"/tmp/testing/"
           :if-exists :supersede))
  (fetch (make-instance 'github-source
                        :repository "fukamachi/qlot"
                        :reference (make-instance 'git-tag :value "1.4.0"))
         #P"/tmp/testing/" :if-exists :supersede)
  (fetch (make-instance 'sourcehut-source
                        :repository "paulapatience/fanion")
         #P"/tmp/testing/"
         :if-exists :supersede)
  (fetch (make-instance 'git-source
                        :name "fanion"
                        :url "https://git.sr.ht/~paulapatience/fanion")
         #P"/tmp/testing/"
         :if-exists :supersede)
  (fetch (make-instance 'sourcehut-source
                        :repository "paulapatience/fanion"
                        :reference (make-instance 'git-tag :value "v0.1.0"))
         #P"/tmp/testing/"
         :if-exists :supersede)
  (fetch (make-instance 'sourcehut-source
                        :repository "paulapatience/fanion"
                        :reference (make-instance 'git-tag :value "v0.1.0"))
         #P"/tmp/testing/"
         :if-exists nil)
  (fetch (make-instance 'http-source
                        :name "myfanion"
                        :url "file:///tmp/testing/myfanion.tar.gz")
         #P"/tmp/testing/"
         :if-exists :supersede)

  (parse (make-instance 'qlfile-client)
         (asdf:system-relative-pathname "cesogen" "qlfile"))

  nil)
