;;;; cesogen.asd — ASDF system definition for Cesogen
;;;;
;;;; SPDX-FileCopyrightText: Copyright (c) 2023-2024 Paul A. Patience <paul@apatience.com>
;;;; SPDX-License-Identifier: MIT

;;;* Principal systems

(defsystem "cesogen"
  :version "0.1.0"
  :description "Cellular solid generator."
  :author "Paul A. Patience"
  :mailto "paul@apatience.com"
  :license "MIT (Expat)"
  :class :package-inferred-system
  :depends-on ("cesogen/all")
  :in-order-to ((test-op (test-op "cesogen/test"))))

(defsystem "cesogen/cli"
  :description "Command-line interface for Cesogen."
  :author "Paul A. Patience"
  :mailto "paul@apatience.com"
  :license "MIT (Expat)"
  :build-operation "program-op"
  :build-pathname "cesogen"
  :entry-point "cesogen/cli::entry-point"
  :depends-on ("cesogen/cesogen-cli"))

(defsystem "cesogen/cli-static"
  :description "Command-line interface for Cesogen, statically linked."
  :author "Paul A. Patience"
  :mailto "paul@apatience.com"
  :license "MIT (Expat)"
  ;; Omit :DEFSYSTEM-DEPENDS-ON so that the other systems need not
  ;; depend on asdf-release-ops.
  :build-operation "asdf-release-ops:static-program-op"
  :build-pathname "cesogen"
  :entry-point "cesogen/cli::entry-point"
  :depends-on ("cesogen/cesogen-cli"))

(defsystem "cesogen/gui"
  :description "Graphical user interface for Cesogen."
  :author "Paul A. Patience"
  :mailto "paul@apatience.com"
  :license "MIT (Expat)"
  :build-operation "program-op"
  :build-pathname "cesogen-gui"
  :entry-point "cesogen/gui::entry-point"
  :depends-on ("cesogen/cesogen-gui"))

(register-system-packages "alloy" '(#:org.shirakumo.alloy))
(register-system-packages "alloy-glfw" '(#:org.shirakumo.alloy.renderers.glfw))
(register-system-packages "alloy-windowing" '(#:org.shirakumo.alloy.windowing))
(register-system-packages "bordeaux-threads" '(#:bt2))

(defsystem "cesogen/test"
  :description "Test suite for Cesogen."
  :author "Paul A. Patience"
  :mailto "paul@apatience.com"
  :license "MIT (Expat)"
  :class :package-inferred-system
  :depends-on ("cesogen/test-all")
  :perform (test-op (o c) (symbol-call '#:cesogen/test-all '#:test)))
