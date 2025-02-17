
Estimation of GFP-tagged RNA numbers from temporal fluorescence intensity data
by Hakkinen and Ribeiro
==============================================================================

Compiling
---------

The functions are provided as MATLAB extension (MEX) files. To use the
functions, they must be first copiled in the appropriate platform. For this, a
C compiler is required, which may or may not be provided with MATLAB.

A command similar to the following can be used to compile the files. This has
been successfully used by the authors with MATLAB R2011b and Microsoft Visual
Studio 2010.
  stat= dir('*.c');
  for j=1:numel(stat),
    mex('-O','-largeArrayDims',stat(j).name);
  end


Usage
-----

The provided M-files detail the call syntax for each function. You can type
`help <function>` in MATLAB prompt to print this information.

If you use these functions, please cite our article:
Hakkinen A & Ribeiro AS, "Estimation of GFP-tagged RNA numbers from temporal fluorescence intensity data", Bioinformatics 31(1): 69-75, 2015

License
-------

All the files are distributed under Mozilla Public License, version 1.1. See
LICENSE.txt (or obtain your copy at: http://www.mozilla.org/MPL/1.1/) for
details.
