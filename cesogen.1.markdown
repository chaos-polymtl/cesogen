# NAME

`cesogen` --- cellular solid generator

# SYNOPSIS

| `cesogen`{.Nm} \[`-v`{.Fl}\] \[`-b`{.Fl} `bounds`{.variable}\]
  \[`-o`{.Fl} `file`{.variable}\] \[`-s`{.Fl} `spacing`{.variable}\]
  \[`--backtrace`{.Fl}\] \[`--help`{.Fl}\] \[`@`{.Cm}`file`{.variable}\]
  `sdf`{.variable} \[`unop`{.variable} \[`arg ...`{.variable}\]\]\*
  \[`sdf`{.variable} \[`unop`{.variable} \[`arg ...`{.variable}\]\]\*
  \[`binop`{.variable}\]\]\*

# DESCRIPTION

The `cesogen`{.Nm} utility is a mesh generator for cellular solids and
general signed distance functions (SDFs). It knows the SDFs of various
primitive shapes and also triply periodic, minimal surface (TPMS)--like
surfaces (TPMS-likes) --- a kind of cellular solid --- which it can
combine via SDF operations like the standard mathematical
transformations and boolean operators to finally generate a triangle
mesh via the marching cubes algorithm.

The non-option arguments consist of a partially stack-oriented,
domain-specific language for combining SDFs. It consists of two kinds of
words, which can be single or compound: SDF specifiers and SDF
operations. The SDF specifiers (`sdf`{.variable}) represent unmodified
SDFs; whenever they appear, the corresponding SDF is pushed onto a
stack. The SDF operations are mixfix operations that take a certain
number of SDFs on the left, which are popped from the stack, and any
remaining arguments on the right, and produce an SDF which is pushed
onto the stack. The operations are termed SDF-nullary, SDF-unary
(`unop`{.variable}) and SDF-binary (`binop`{.variable}) according to the
number of SDFs they take on the left, i.e., 0, 1 or 2, respectively.
Since SDF-nullary operations look a lot like SDF specifiers, they are
described alongside them, and SDF operations are assumed to consist only
of SDF-unary and SDF-binary operations.

The options are as follows:

`--backtrace`{.Fl}

:   Print backtrace on error.

`--help`{.Fl}

:   Print help message and exit.

`-b`{.Fl} `lx`{.variable},`ly`{.variable},`lz`{.variable},`ux`{.variable},`uy`{.variable},`uz`{.variable}

:   Use a contouring grid with the specified bounds instead of the
    default, where (`lx`{.variable},`ly`{.variable},`lz`{.variable}) and
    (`ux`{.variable},`uy`{.variable},`uz`{.variable}) are the lower and
    upper corners of the corresponding bounding box, respectively.

    The default bounds are estimated from the SDFs and SDF operations
    provided and may be wrong. Estimated lower and upper bounds equal to
    negative and positive infinity, respectively, are clamped to -1
    and 1, respectively.

`-o`{.Fl} `file`{.variable}

:   Write to `file`{.variable} instead of [out.ply]{.Pa}. The file
    format is determined from the file extension. The following
    extensions are recognized:

    .obj

    :   OBJ format, text.

    .off

    :   OFF format, text.

    .ply

    :   PLY format, binary.

    .vtk

    :   VTK format, binary.

    .stl

    :   STL format, binary.

    The extensions are matched case insensitively.

`-s`{.Fl} `s`{.variable}\| `sx`{.variable},`sy`{.variable},`sz`{.variable}

:   Use a contouring grid with the specified spacing instead of the
    default, where `s`{.variable} applies to all dimensions and
    `sx`{.variable}, `sy`{.variable} and `sz`{.variable} apply to the
    dimensions individually.

    The default spacing usually results in a coarse mesh suitable for
    preliminary inspection, and is computed from a grid size which is
    itself computed from the bounds\' shortest dimension.

`-v`{.Fl}

:   Print diagnostic messages.

`@`{.Cm}`file`{.variable}

:   Recursively substitute this option in the command-line arguments
    with the whitespace-separated arguments contained in
    `file`{.variable}. This option may appear anywhere in the
    command-line.

    Whitespace consists of spaces, tabs, carriage return and linefeed.
    Text within single or double quotes is treated as one argument, and
    a backslash escapes any subsequent character, within and without
    quotes, but does not prevent the interpretation of this option.
    Write `@@`{.Ql} for an argument starting with a literal `@`{.Ql}.

# SDF SPECIFIERS

The built-in, primitive SDFs are the following:

`sphere`{.Ic}

:   Unit sphere.

`cylinder`{.Ic}

:   Unit cylinder (infinitely long).

`box`{.Ic}

:   Unit box (half-width of 1).

The primitive SDFs are centered at the origin, and if applicable,
oriented along the [z]{.Ms} axis.

The built-in TPMS-likes are the following:

`tpms.gyroid`{.Ic}

:   Schoen\'s G surface.

`tpms.d`{.Ic}

:   Schwarz\'s D (diamond) surface.

`tpms.p`{.Ic}

:   Schwarz\'s P (primitive) surface.

`tpms.iwp`{.Ic}

:   Schoen\'s I-WP surface.

`tpms.neovius`{.Ic}

:   Neovius\'s surface.

`tpms.c-y`{.Ic}

:   Ficher-Koch C(Y) surface.

`tpms.lidinoid`{.Ic}

:   Lidinoid surface.

`tpms.octo`{.Ic}

:   Schoen\'s O,C-TO surface.

`tpms.frd`{.Ic}

:   Schoen\'s F-RD surface.

`tpms.s`{.Ic}

:   Fischer-Koch S surface.

`tpms.p-plus-c-p`{.Ic}

:   P+C(P) surface.

`tpms.split-p`{.Ic}

:   Split P surface.

`tpms.f`{.Ic}

:   F surface.

`tpms.c-d`{.Ic}

:   Schoen\'s C(D) surface.

`tpms.gprime`{.Ic}

:   G′ surface.

`tpms.gprime2`{.Ic}

:   G′₂ surface.

`tpms.dprime`{.Ic}

:   D′ surface.

`tpms.k`{.Ic}

:   Karcher\'s K surface.

`tpms.c-s`{.Ic}

:   C(S) surface. (Not Ficher-Koch C(S).)

`tpms.y`{.Ic}

:   Fischer-Koch Y surface.

`tpms.pmy`{.Ic}

:   ±Y surface.

`tpms.c-pmy`{.Ic}

:   C(±Y) surface.

`tpms.c-i2ystarstar`{.Ic}

:   C(I2-Y\*\*) surface.

`tpms.w`{.Ic}

:   W surface.

`tpms.qstar`{.Ic}

:   Q\* surface.

`tpms.c-g`{.Ic}

:   C(G) surface.

`tpms.slotted-p`{.Ic}

:   Slotted P surface.

The TPMS-likes are infinitely periodic along all three dimensions and
their unit cells are of size 1×1×1.

The SDF-nullary operations are the following:

`file`{.Ic} `file`{.variable}

:   Read `file`{.variable} as a mesh and compute its SDF. The file
    format is determined from the file extension. The following
    extensions are recognized:

    .obj

    :   OBJ format, text.

    .off

    :   OFF format, text or binary.

    .ply

    :   PLY format, text or binary.

    .stl

    :   STL format, text or binary.

    The extensions are matched case insensitively.

`equation`{.Ic} `string`{.variable}

:   Parse `string`{.variable} as an infix expression representing the
    implicit equation of an SDF with a right-hand side of 0. The
    implicit variables `x`{.Cm}, `y`{.Cm}, and `z`{.Cm} are the point
    coordinates. The supported operators are the following:

    `+`{.Cm}

    :   Unary plus and addition.

    `-`{.Cm}

    :   Negation and subtraction.

    `*`{.Cm}

    :   Multiplication.

    `/`{.Cm}

    :   Division.

    `^`{.Cm}

    :   Exponentiation.

    `()`{.Cm}

    :   Grouping.

    The supported functions are the following:

    `abs`{.Cm}

    :   Absolute value.

    `exp`{.Cm}

    :   Exponential.

    `log`{.Cm}, `log2`{.Cm}, `log10`{.Cm}

    :   Natural, base-2 and base-10 logarithms.

    `sqrt`{.Cm}, `cbrt`{.Cm}

    :   Square and cube roots.

    `sin`{.Cm}, `cos`{.Cm}, `tan`{.Cm}

    :   Trigonometric functions.

    `asin`{.Cm}, `acos`{.Cm}, `atan`{.Cm}

    :   Inverse trigonometric functions.

    `sinh`{.Cm}, `cosh`{.Cm}, `tanh`{.Cm}

    :   Hyperbolic functions.

    `asinh`{.Cm}, `acosh`{.Cm}, `atanh`{.Cm}

    :   Inverse hyperbolic functions.

    The supported constants are the following:

    `pi`{.Cm}

    :   Half-circle constant.

# SDF OPERATIONS

The SDF-unary operations are the following:

`complement`{.Ic}

:   Boolean complement.

`offset`{.Ic} `d`{.variable}

:   Morphologically dilate by `d`{.variable}.

`shell`{.Ic} `d`{.variable}

:   Take the shell of thickness `d`{.variable}.

`move`{.Ic} `dx`{.variable},`dy`{.variable},`dz`{.variable}

:   Translate by vector
    (`dx`{.variable},`dy`{.variable},`dz`{.variable}.)

`scale`{.Ic} `k`{.variable}

:   Scale isotropically by factor `k`{.variable}.

`scale`{.Ic} `kx`{.variable},`ky`{.variable},`kz`{.variable}

:   Scale anisotropically by factors
    `kx`{.variable},`ky`{.variable},`kz`{.variable}.

`rotate`{.Ic} `vx`{.variable},`vy`{.variable},`vz angle`{.variable}

:   Rotate about axis (`vx`{.variable},`vy`{.variable},`vz`{.variable})
    by `angle.`{.variable}

`orient`{.Ic} `vx`{.variable},`vy`{.variable},`vz`{.variable}

:   Orient along axis (`vx`{.variable},`vy`{.variable},`vz`{.variable}.)

The SDF-binary operations are the following:

`union`{.Ic}

:   Boolean union.

`intersection`{.Ic}

:   Boolean intersection.

`difference`{.Ic}

:   Boolean difference.

The SDF-binary operations are all approximate, indeed so are some
SDF-unary operations, depending on their arguments.

# EXIT STATUS

The `cesogen`{.Nm} utility exits 0 on success, and \>0 if an error
occurs.

# EXAMPLES

Generate a cubic gyroid, writing to [out.ply]{.Pa}:

    $ cesogen tpms.gyroid

Generate a spherical gyroid:

    $ cesogen tpms.gyroid sphere intersection

Generate an hourglass:

    $ cesogen cylinder scale 1/2 orient 1,0,0 move 0,-1,0 complement \
              cylinder scale 1/2 orient 1,0,0 move 0,1,0 complement \
              intersection

# SEE ALSO

[Various TPMS equations](https://github.com/jwf23/Equation-Based-Lattice-Structure-Dataset)

# AUTHORS

[Paul A. Patience]{.An} ⟨<paul@apatience.com>⟩
