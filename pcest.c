
/* This file is subject to Mozilla Public License.
   See LICENSE.txt for details. */

/* $Id: pcestmex.c ad7215853fbf 2014-04-23 18:22:39 +0300 aha $ */

/* Last updated: Feb 21, 2014
   Copyright (c) 2013-2014 Antti Hakkinen */

#include <mex.h>

/***************************************
  Configuration
 **************************************/

#define MEXFILENAME "pcest"

typedef double FLOAT;
#define FLOAT_CLASS mxDOUBLE_CLASS
#define FLOAT_NAME "double"

typedef uint32_T UNSIGNED;
#define UNSIGNED_CLASS mxUINT32_CLASS
#define UNSIGNED_NAME "uint32"

/***************************************
  Main functions
 **************************************/

static
void
pcestvals(UNSIGNED *indices, FLOAT *values, const UNSIGNED *plens, const FLOAT *pdata, UNSIGNED size, UNSIGNED order)
{
	UNSIGNED i, j, plen;
	FLOAT pval;
	UNSIGNED k;
	/* Iterate through pieces */
	i = size;
	for (j = order; j > 0; --j)
	{
		/* Write piece data */
		plen = plens[(i-1)+(j-1)*size];
		if (plen > i)
		{
			/* Data is invalid if we enter here--
				put in all zeros instead of segfaulting */
			for (i = 0; i < size; ++i)
				indices[i] = 0;
			return;
		}
		pval = pdata[(i-1)+(i-plen)*size];
		for (k = 0; k < plen; ++k)
		{
			--i;
			indices[i] = j;
			values[i] = pval;
		}
	}
}

static
void
pcest(UNSIGNED *indices, const UNSIGNED *plens, UNSIGNED size, UNSIGNED order)
{
	UNSIGNED i, j, plen, k;
	/* Iterate throuhg pieces */
	i = size;
	for (j = order; j > 0; --j)
	{
		/* Write piece index */
		plen = plens[(i-1)+(j-1)*size];
		if (plen > i)
		{
			/* Data is invalid */
			for (i = 0; i < size; ++i)
				indices[i] = 0;
			return;
		}
		for (k = 0; k < plen; ++k)
			indices[--i] = j;
	}
}

/***************************************
  MEX interface
 **************************************/

#define ISFULLREALUNSIGNEDMATRIX(arg) \
	(!mxIsSparse((arg)) && !mxIsComplex((arg)) && mxGetClassID((arg)) == UNSIGNED_CLASS)

#define ISFULLREALFLOATMATRIX(arg) \
	(!mxIsSparse((arg)) && !mxIsComplex((arg)) && mxGetClassID((arg)) == FLOAT_CLASS)

#define MATRIX_ISVECTOR(size_ptr, arg) \
	(mxGetM((arg)) == (*(size_ptr) = mxGetNumberOfElements((arg))) || mxGetN((arg)) == *(size_ptr))

#define CHECKSIZE(size) \
	(!((size_t)(size) > (size_t)(unsigned)-1))

static
FLOAT
clamporder(FLOAT order, mwSize size)
{
	if (order < 0.)
		return 0;
	else if (order > (FLOAT)size)
		return (FLOAT)size;
	else
		return floor(order);
}

void
mexFunction(int nlhs, mxArray **plhs, int nrhs, const mxArray **prhs)
{
	const UNSIGNED *plens;
	mwSize size;
	const FLOAT *pdata;
	FLOAT infty;
	mwSize ordersize;
	const FLOAT *order;
	UNSIGNED *jhat;
	FLOAT *yhat;
	mwSize i;
	/* Check input arguments */
	if (nrhs < 1)
		mexErrMsgIdAndTxt(MEXFILENAME ":minrhs", "Not enough input arguments.");
	plens = (const UNSIGNED *)mxGetData(prhs[0]);
	size = mxGetM(prhs[0]);
	if (!ISFULLREALUNSIGNEDMATRIX(prhs[0]))
		mexErrMsgIdAndTxt(MEXFILENAME ":plens", "The input PLENS must be a full real " UNSIGNED_NAME "matrix.");
	pdata = NULL;
	if (nrhs >= 2 && !mxIsEmpty(prhs[1]))
	{
		if (!ISFULLREALFLOATMATRIX(prhs[1]) || !(mxGetM(prhs[1]) == size && mxGetN(prhs[1]) == size))
			mexErrMsgIdAndTxt(MEXFILENAME ":pdata", "The input PDATA must be a %g-by-%g full real " FLOAT_NAME " matrix.", (double)size, (double)size);
		pdata = (const FLOAT *)mxGetData(prhs[1]);
	}
	infty = (FLOAT)mxGetInf();
	ordersize = 1;
	order = &infty;
	if (nrhs >= 3 && !mxIsEmpty(prhs[2]))
	{
		if (!ISFULLREALFLOATMATRIX(prhs[2]) || !MATRIX_ISVECTOR(&ordersize, prhs[2]))
			mexErrMsgIdAndTxt(MEXFILENAME ":order", "The input ORDER must be a full real " FLOAT_NAME " vector.");
		order = (const FLOAT *)mxGetData(prhs[2]);
	}
	if (nrhs >= 4)
		mexErrMsgIdAndTxt(MEXFILENAME ":maxrhs", "Too many input arguments.");
	if (!CHECKSIZE(size))
		mexErrMsgIdAndTxt(MEXFILENAME ":size", "The inputs specify too large a problem.");
	/* Create output arguments & solve problem */
	plhs[0] = mxCreateNumericMatrix(size, ordersize, UNSIGNED_CLASS, mxREAL);
	jhat = (UNSIGNED *)mxGetData(plhs[0]);
	if (nlhs >= 2)
	{
		/* User wants values as well, create a matrix for them */
		plhs[1] = mxCreateNumericMatrix(size, ordersize, FLOAT_CLASS, mxREAL);
		yhat = (FLOAT *)mxGetData(plhs[1]);
		/* Solve problem */
		for (i = 0; i < ordersize; ++i)
			pcestvals(&jhat[i*size], &yhat[i*size], plens, pdata, (UNSIGNED)size, (UNSIGNED)clamporder(order[i], size));
	}
	else
		/* Solve problem */
		for (i = 0; i < ordersize; ++i)
			pcest(&jhat[i*size], plens, (UNSIGNED)size, (UNSIGNED)clamporder(order[i], size));
}
