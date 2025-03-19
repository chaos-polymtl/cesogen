# * Makefile — Recipes for building Cesogen
#
# SPDX-FileCopyrightText: Copyright (c) 2023-2025 Paul A. Patience <paul@apatience.com>
# SPDX-License-Identifier: MIT

DYNSIZE=16384

all: cesogen cesogen-gui

# Phony to delegate to ASDF the detection of modifications.
.PHONY: cesogen
cesogen:
	sbcl --dynamic-space-size ${DYNSIZE} --script scripts/build.lisp

# Phony to delegate to ASDF the detection of modifications.
.PHONY: cesogen-gui
cesogen-gui:
	sbcl --dynamic-space-size ${DYNSIZE} --script scripts/build.lisp --gui

cesogen.1.markdown: cesogen.1
	pandoc -f mdoc -t markdown -o cesogen.1.markdown cesogen.1

container-musl:
	podman build -f Containerfile.musl --build-arg DYNSIZE=${DYNSIZE} --target artifact -o . .

container-glibc:
	podman build -f Containerfile.glibc --build-arg DYNSIZE=${DYNSIZE} --target artifact -o . .

container-static:
	podman build -f Containerfile.static --build-arg DYNSIZE=${DYNSIZE} --target artifact -o . .

clean:
	rm -f cesogen
