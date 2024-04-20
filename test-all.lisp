;;;; test-all.lisp — Test suite for Cesogen
;;;;
;;;; SPDX-FileCopyrightText: Copyright (c) 2023-2024 Paul A. Patience <paul@apatience.com>
;;;; SPDX-License-Identifier: MIT

;;;* Package definition

(uiop:define-package #:cesogen/test-all
  (:use #:common-lisp)
  (:import-from #:cesogen/test-serdes #:test-serdes)
  (:import-from #:cesogen/test-contour #:test-contour)
  (:import-from #:try)
  (:export #:test))
(in-package #:cesogen/test-all)

;;;* Implementation

(try:deftest test-all ()
  (test-serdes)
  (test-contour))

;;;** Entry point

(defun test (&key (debug try:*debug*) (print '(or try:failure try:unexpected-success)))
  (fresh-line)
  (princ
   (let ((*package* (find-package '#:common-lisp))) ; Qualify names in REPL
     (try:warn-on-tests-not-run ((find-package '#:cesogen/test-all))
       (try:try 'test-all :debug debug :print print)))))
