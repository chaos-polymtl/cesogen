;;;; all.lisp — Agreggate of Cesogen library packages
;;;;
;;;; SPDX-FileCopyrightText: Copyright (c) 2023 Paul A. Patience <paul@apatience.com>
;;;; SPDX-License-Identifier: MIT

;;;* Package definition

(uiop:define-package #:cesogen/all
  (:nicknames #:cesogen)
  (:documentation "Aggregate of Cesogen library packages.
It reexports the [CESOGEN/MESH][package], [CESOGEN/CONTOUR][package],
[CESOGEN/FIELDS][package], [CESOGEN/PROXIMITY][package] and
[CESOGEN/SERDES][package] packages.")
  (:use #:common-lisp)
  (:use-reexport #:cesogen/mesh
                 #:cesogen/contour
                 #:cesogen/fields
                 #:cesogen/proximity
                 #:cesogen/serdes)
  (:shadowing-import-from #:cesogen/fields #:identity #:union #:intersection #:complement))
(in-package #:cesogen/all)
