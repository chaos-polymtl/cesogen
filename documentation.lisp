;;;; documentation.lisp — Documentation for Cesogen
;;;;
;;;; SPDX-FileCopyrightText: Copyright (c) 2023 Paul A. Patience <paul@apatience.com>
;;;; SPDX-License-Identifier: MIT

;;;* Package definition

(uiop:define-package #:cesogen/documentation
  (:use #:common-lisp)
  (:import-from #:cesogen)
  (:import-from #:cesogen/mesh #:@cesogen-mesh)
  (:import-from #:cesogen/contour #:@cesogen-contour)
  (:import-from #:cesogen/fields #:@cesogen-fields)
  (:import-from #:cesogen/proximity #:@cesogen-proximity)
  (:import-from #:cesogen/serdes #:@cesogen-serdes)
  (:import-from #:cesogen/cli #:@cesogen-cli)
  (:import-from #:mgl-pax #:defsection #:section))
(in-package #:cesogen/documentation)

;;;* Documentation

(defsection @cesogen-manual (:title "Cesogen Manual")
  (@cesogen-introduction section)
  (@cesogen-getting-started section)
  (@cesogen-tutorial section)
  (@cesogen-library section)
  (@cesogen-cli section)
  (@cesogen-current-issues section)
  (@cesogen-future-additions section)
  (@cesogen-bikeshedding section)
  (@cesogen-similar-software section))

;;;** Introduction

(defsection @cesogen-introduction (:title "Introduction")
  "Cesogen is a Common Lisp library and command-line program for generating
cellular solids.

Cesogen is currently under active development and its API is unstable, but
it follows [semantic versioning](https://semver.org/) so breaking
changes will be indicated by an appropriate bump in version number.")

;;;** Getting started

(defsection @cesogen-getting-started (:title "Getting started"))

;;;** Tutorial

(defsection @cesogen-tutorial (:title "Tutorial"))

;;;** Cesogen library

(defsection @cesogen-library (:title "Cesogen library")
  ("cesogen" asdf:system)
  (@cesogen-packages section)
  (@cesogen-mesh section)
  (@cesogen-contour section)
  (@cesogen-fields section)
  (@cesogen-proximity section)
  (@cesogen-serdes section))

(defsection @cesogen-packages (:title "Constituent packages")
  (cesogen package)
  (cesogen/mesh package)
  (cesogen/contour package)
  (cesogen/fields package)
  (cesogen/proximity package)
  (cesogen/serdes package))

;;;** Current issues

(defsection @cesogen-current-issues (:title "Current issues"))

;;;** Future additions

(defsection @cesogen-future-additions (:title "Future additions"))

;;;** Bikeshedding

(defsection @cesogen-bikeshedding (:title "Bikeshedding"))

;;;** Similar software

(defsection @cesogen-similar-software (:title "Similar software")
  "Other cellular solid generators include:

- [ScaffoldStructures](https://github.com/BAMresearch/ScaffoldStructures)
- [MSLattice](https://github.com/MSLattice)
- [MiniSurf](https://github.com/mengtinh/MiniSurf_v2.0)
- [Scaffolder](https://github.com/nodtem66/Scaffolder)
- [TPMS Designer](https://github.com/Alistairj43/TPMS-Designer)
- [FLatt Pack](https://github.com/ian27ax/FLatt_Pack_dist)
- [ASLI](https://github.com/tpms-lattice/ASLI)
- [MaSMaker](https://github.com/CONMAD-CIDESIMX/MaSMaker)
- [Lattice_Karak](https://github.com/Kamal-k-s/Lattice)
- [MD-TPMS](https://github.com/Lucx027/MultiDimensional_TPMS)")
