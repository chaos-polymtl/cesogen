<!--
SPDX-FileCopyrightText: Copyright (c) 2024 Paul A. Patience <paul@apatience.com>
SPDX-License-Identifier: MIT
-->

# Cesogen

Signed distance function processor and cellular solid generator.

NOTE: This version is alpha, and is provided only for users that have
read the preprint presenting this software and are interested in
evaluating the software.
The main branch is freely rebased to, and patches are not wanted.
The initial release, 0.1.0, will be released when the article is
accepted or when the software otherwise reaches a viable stability,
whichever occurs first.

## Description

Cesogen is a command-line utility and Common Lisp library for
manipulating signed distance functions and generating cellular solid
meshes.

The guiding principle in the development of Cesogen is to have a
command-line interface for generating cellular solids such that their
design can be guided by blackbox optimization.

Cesogen is currently under active development.
The utility's API is unstable, but it follows [Semantic Versioning][] so
breaking changes will be indicated by an appropriate bump in version
number.
The library's API is subject to change completely and without warning at
any time; its development is guided entirely by the needs of the
utility.
You are advised to avoid the library API until it has become more
stable, at which point it will follow Semantic Versioning as well.

[Semantic Versioning]: https://semver.org/spec/v2.0.0.html

## Installing the utility

The Cesogen utility is not packaged for any operating systems, so you
must download, build and install it manually.
See the next section for instructions on installing the library.

Cesogen depends on SBCL and various Common Lisp dependencies which may
be fetched automatically.
Fetching the dependencies depends on curl and tar, both of which are
installed by default in macOS and Windows.
If curl is missing or of a version earlier than 7.67.0, which is
possible on various Unix-likes, install it with a variant of

```sh 
apt-get install curl # Debian
brew install curl    # macOS
```

In the following instructions, wherever make is invoked, an alternative
invocation is written below without it.
The former is preferred, but the latter may be used when the platform
does not have make by default and installing it is onerous, e.g.,
Windows.

Install SBCL according to your platform:

```sh
apt-get install sbcl     # Debian
brew install sbcl        # macOS
winget install SBCL.SBCL # Windows
```

Download and extract the latest release of Cesogen:

```sh
curl https://git.sr.ht/~paulapatience/cesogen/archive/v0.1.0.tar.gz | tar -xf-
```

From within the extracted directory, fetch the Common Lisp dependencies:

```sh
make fetch-depends
# or 
sbcl --script scripts/passel-fetch.lisp -o ext -v qlfile
```

On Windows, tar may complain about the `asdf-*/contrib/debug.lisp` file.
It is a symbolic link which is not created, and it is unnecessary for
Cesogen.

Build the utility:

```sh
make
# or
sbcl --script scripts/build.lisp
```

To install the utility on Unix-likes with make, run the following,
possibly as superuser:

```sh
make install
```

The [`Makefile`](Makefile) provides various configuration variables,
including `PREFIX` (which defaults to `/usr/local`), `BINDIR` and
`MANDIR`, all of which are documented, along with the available targets
and more detailed installation instructions, in the
[manual](cesogen.markdown).

## Installing the library

Cesogen is not available on [Quicklisp][], so you will need to download
and extract it to a location known to ASDF or Quicklisp:

```sh
mkdir -p $XDG_DATA_HOME/common-lisp/source
curl https://git.sr.ht/~paulapatience/cesogen/archive/v0.1.0.tar.gz | 
  tar -C $XDG_DATA_HOME/common-lisp/source -xf-
```

The Cesogen library depends only on ASDF/UIOP and [Pathname-Utils][].
It is developed on SBCL, but should be compatible with any conventional
Common Lisp implementation.
The utility has been tested only on SBCL.
The [`qlfile`](qlfile) contains the full list of transitive
dependencies; other versions of libraries may be compatible.

The utility may be built with dependencies provided by the system
through ASDF and Quicklisp, but in order to do so via make(1), they must
be visible to ASDF.

[Quicklisp]: https://www.quicklisp.org/beta/releases.html
[Pathname-Utils]: https://shinmera.github.io/pathname-utils/

## Examples

Print a formatted version of the `config.prm` file to standard output,
using 2-space indents:

```sh
parament config.prm
```

Same, but with 4-space indents:

```sh
parament -s 4 config.prm
```

In-place modify the configuration file:

```sh
parament -i config.prm
```

In-place modify the configuration file, creating a backup copy named
`config.prm.bak`:

```sh
parament -i.bak config.prm
```

Add entry `a.b.c` with value 42 to `config.prm`:

```sh
parament -i -r 'a.b.c=42' config.prm
```

Delete entry `a.b.c` from `config.prm`:

```sh
parament -i -r 'a.b.c ->' config.prm
```

Relocate entry `a.b.c` to `a.d.e` in `config.prm`:

```sh
parament -i -r 'a.b.c -> a.d.e' config.prm
```

Relocate entry `a.b.c` to `a.d.e`, also changing its value to 42, in
`config.prm`:

```sh
parament -i -r 'a.b.c -> a.d.e=42' config.prm
```

## Documentation

Cesogen is documented in its manual, which consists of an embellished
version of this README supplemented with the [cesogen(1)](cesogen.1)
manual page, reformatted, and the library API reference.
The manual is available in [Markdown form](cesogen.markdown) and in PDF
form, the latter of which is distributed only alongside the release
archive.

The manual is regenerated only at each release, so in order to consult
the latest available version, you will need to build it manually:

```sh
make markdown pdf
```

Building the manual requires [mandoc][] and [MGL-PAX][], and building
the PDF manual further requires [Pandoc][], LuaLaTeX and suitable LaTeX
packages.

[mandoc]: https://mandoc.bsd.lv/
[MGL-PAX]: https://melisgl.github.io/mgl-pax-world/pax-manual.html
[Pandoc]: https://pandoc.org/

## Current issues

Everything.

## See also

Other cellular solid generators include:

- [ScaffoldStructures](https://github.com/BAMresearch/ScaffoldStructures)
- [MSLattice](https://github.com/MSLattice)
- [MiniSurf](https://github.com/mengtinh/MiniSurf_v2.0)
- [Scaffolder](https://github.com/nodtem66/Scaffolder)
- [TPMS Designer](https://github.com/Alistairj43/TPMS-Designer)
- [FLatt Pack](https://github.com/ian27ax/FLatt_Pack_dist)
- [ASLI](https://github.com/tpms-lattice/ASLI)
- [MaSMaker](https://github.com/CONMAD-CIDESIMX/MaSMaker)
- [Lattice_Karak](https://github.com/Kamal-k-s/Lattice)
- [MD-TPMS](https://github.com/Lucx027/MultiDimensional_TPMS)

Of those, only Scaffolder and ASLI have command-line interfaces.

## Acknowledgments

The API of the CESOGEN/FIELDS package is inspired by [fogleman/sdf][]'s,
and some of the operations are implemented in the same way.

Some of the SDF formulas are from Inigo Quilez's list of 
[signed distance functions][distfunctions].

The CESOGEN/PROXIMITY package contains a refactored port of parts of the
MIT licensed, [TriangleMeshDistance][] C++ library.

[meshio][] was invaluable in developing and testing the CESOGEN/SERDES
package.

[fogleman/sdf]: https://github.com/fogleman/sdf
[distfunctions]: https://iquilezles.org/articles/distfunctions/
[TriangleMeshDistance]: https://github.com/InteractiveComputerGraphics/TriangleMeshDistance
[meshio]: https://github.com/nschloe/meshio

## License

This project is licensed under the [MIT license (Expat)](LICENSE).

Unless you explicitly state otherwise, any contribution intentionally
submitted by you for inclusion in this project shall be licensed as
above, without any additional terms or conditions.
