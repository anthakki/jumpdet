
/* This file is subject to Mozilla Public License.
   See LICENSE.txt for details. */

/* $Id: miniupmex.c 232c51bc6d4e 2014-05-07 12:03:17 +0300 aha $ */

/* Last updated: Apr 24, 2014
   Copyright (c) 2014 Antti Hakkinen */

#include <mex.h>

/***************************************
  Configuration
 **************************************/

#define MEXFILENAME "miniup"

typedef double FLOAT;
#define FLOAT_CLASS mxDOUBLE_CLASS
#define FLOAT_NAME "double"

typedef uint32_T UNSIGNED;
#define UNSIGNED_CLASS mxUINT32_CLASS
#define UNSIGNED_NAME "uint32"

/***************************************
  Functions for curve fitting
 **************************************/

static
FLOAT
miniup(UNSIGNED *indices, FLOAT *scratch, const FLOAT *costs, UNSIGNED classes, UNSIGNED size)
{
	UNSIGNED j;
	FLOAT *sumcosts, best, sumprev;
	UNSIGNED i;
	/* Handle zero classes */
	if (classes < 1)
	{
		/* Put erroneus values */
		for (j = 0; j < size; ++j)
			indices[j] = 0;
		/* Return NaN for score */
		return mxGetNaN();
	}
	/* Handle zero samples */
	if (size < 1)
		return 0.;
	/* Designate scratch space */
	sumcosts = &scratch[0];
	/* Compute first column of cumulative costs */
	best = costs[0];
	sumcosts[0] = best;
	for (i = 1; i < classes; ++i)
	{
		if (costs[i] < best)
			best = costs[i];
		sumcosts[i] = best;
	}
	/* Rest */
	for (j = 1; j < size; ++j)
	{
		/* First row */
		sumprev = sumcosts[0+(j-1)*classes];
		best = costs[0+j*classes];
		sumcosts[0+j*classes] = sumprev + best;
		/* Rest */
		for (i = 1; i < classes; ++i)
		{
			if (costs[i+j*classes] < best)
				best = costs[i+j*classes];
			if (sumcosts[i+(j-1)*classes] + costs[i+j*classes] < sumprev + best)
			{
				sumprev = sumcosts[i+(j-1)*classes];
				best = costs[i+j*classes];
			}
			sumcosts[i+j*classes] = sumprev + best;
		}
	}
	/* Walk back and populate indices */
	i = classes-1;
	j = size-1;
	best = costs[i+j*classes];
	indices[j] = i+1;
	while (j > 0)
	{
		if (sumcosts[i+j*classes] < sumcosts[i+(j-1)*classes] + costs[i+j*classes])
		{
			--i;
			if (costs[i+j*classes] < best)
				best = costs[i+j*classes];
		}
		else
		{
			--j;
			best = costs[i+j*classes];
		}
		indices[j] = i+1;
	}
	while (i > 0)
	{
		--i;
		if (costs[i+j*classes] < best)
		{
			best = costs[i+j*classes];
			indices[j] = i+1;
		}
	}
	/* Return cost */
	return sumcosts[(classes-1)+(size-1)*classes];
}

/***************************************
  MEX interface
 **************************************/

#define ISFULLREALFLOATMATRIX(arg) \
	(!mxIsSparse((arg)) && !mxIsComplex((arg)) && mxGetClassID((arg)) == FLOAT_CLASS)

#define CHECKSIZE(size) \
	(!((size_t)(size) > (size_t)(unsigned)-1))

void
mexFunction(int nlhs, mxArray **plhs, int nrhs, const mxArray **prhs) 
{
	const FLOAT *costs;
	mwSize classes, size;
	FLOAT *scratch;
	/* Check input arguments */
	if (nrhs < 1)
		mexErrMsgIdAndTxt(MEXFILENAME ":minrhs", "Not enough input arguments.");
	costs = (const FLOAT *)mxGetData(prhs[0]);
	classes = mxGetM(prhs[0]);
	size = mxGetN(prhs[0]);
	if (!ISFULLREALFLOATMATRIX(prhs[0]))
		mexErrMsgIdAndTxt(MEXFILENAME ":costs", "The input COSTS must be a full real " FLOAT_NAME " matrix.");
	if (nrhs >= 2)
		mexErrMsgIdAndTxt(MEXFILENAME ":maxrhs", "Too many input arguments.");
	if (!CHECKSIZE(size))
		mexErrMsgIdAndTxt(MEXFILENAME ":size", "The inputs specify too large a problem.");
	/* Create output array */
	(void)nlhs;
	plhs[0] = mxCreateNumericMatrix(1, size, UNSIGNED_CLASS, mxREAL);
	plhs[1] = mxCreateNumericMatrix(1, 1, FLOAT_CLASS, mxREAL);
	/* Solve problem */
	scratch = (FLOAT *)mxMalloc(classes * size * sizeof(*scratch));
	*(FLOAT *)mxGetData(plhs[1]) = miniup((UNSIGNED *)mxGetData(plhs[0]), scratch, costs, (UNSIGNED)classes, (UNSIGNED)size);
	mxFree(scratch);
}
