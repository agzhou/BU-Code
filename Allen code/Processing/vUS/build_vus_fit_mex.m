% Compile vus_fit_mex.cpp (used by fitVusMex.m). Run once per computer, and again after editing the .cpp.
% Needs a C++ compiler set up with "mex -setup C++" (tested with Microsoft Visual C++ on Windows)
% and a CPU with AVX-512.
thisDir = fileparts(mfilename('fullpath'));
mex('-R2018a', fullfile(thisDir, 'vus_fit_mex.cpp'), '-outdir', thisDir, ...
    'COMPFLAGS=$COMPFLAGS /arch:AVX512 /fp:fast /EHsc /O2')
clear thisDir
