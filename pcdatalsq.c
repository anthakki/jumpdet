
/* This file is subject to Mozilla Public License.
   See LICENSE.txt for details. */

/* $Id: pcdatalsqmex.c ad7215853fbf 2014-04-23 18:22:39 +0300 aha $ */

/* Last updated: Feb 20, 2014
   Copyright (c) 2013-2014 Antti Hakkinen */

#include <mex.h>

/***************************************
  Configuration
 **************************************/

#define MEXFILENAME "pcdatalsq"

typedef double FLOAT;
#define FLOAT_CLASS mxDOUBLE_CLASS
#define FLOAT_NAME "double"

typedef uint32_T UNSIGNED;
#define UNSIGNED_CLASS mxUINT32_CLASS
#define UNSIGNED_NAME "uint32"

/***************************************
  Functions for least-squares
 **************************************/

static
void
pcdatalsqw(FLOAT *pdata, const FLOAT *data, const FLOAT *weights, UNSIGNED size)
{
	UNSIGNED j, i;
	FLOAT sumwxx, sumwx, sumw;
	/* Compute output values */
	for (j = 0; j < size; ++j)
	{
		/* Insert diagonal element */
		sumwxx = weights[j]*data[j]*data[j];
		sumwx = weights[j]*data[j];
		sumw = weights[j];
		pdata[j+j*size] = data[j];
		/* Subsequent elements */
		for (i = j; ++i < size;)
		{
			/* Update running sums */
			sumwxx += weights[i]*data[i]*data[i];
			sumwx += weights[i]*data[i];
			sumw += weights[i];
			/* Compute mean & residual */
			pdata[i+j*size] = sumwx/sumw;
			pdata[j+i*size] = sumwxx - sumwx*sumwx/sumw;
		}
	}
}

static
void
pcdatalsq(FLOAT *pdata, const FLOAT *data, UNSIGNED size)
{
	UNSIGNED j, i;
	FLOAT sumxx, sumx, cnt;
	/* Compute result */
	for (j = 0; j < size; ++j)
	{
		/* First element */
		sumxx = data[j]*data[j];
		sumx = data[j];
		cnt = 1.;
		pdata[j+j*size] = data[j];
		/* Subsequent elements */
		for (i = j; ++i < size;)
		{
			/* Update sum */
			sumxx += data[i]*data[i];
			sumx += data[i];
			cnt += 1.;
			/* Compute mean and residual */
			pdata[i+j*size] = sumx/cnt;
			pdata[j+i*size] = sumxx - sumx*sumx/cnt;
		}
	}
}

/***************************************
  MEX interface
 **************************************/

#define ISFULLREALFLOATMATRIX(arg) \
	(!mxIsSparse((arg)) && !mxIsComplex((arg)) && mxGetClassID((arg)) == FLOAT_CLASS)

#define MATRIX_ISVECTOR(size_ptr, arg) \
	(mxGetM((arg)) == (*(size_ptr) = mxGetNumberOfElements((arg))) || mxGetN((arg)) == *(size_ptr))

#define MATRIX_HASEQUALSIZE(arg1, arg2) \
	(mxGetM((arg2)) == mxGetM((arg1)) && mxGetN((arg2)) == mxGetN((arg1)))

#define CHECKSIZE(size) \
	(!((size_t)(size) > (size_t)(unsigned)-1))

void
mexFunction(int nlhs, mxArray **plhs, int nrhs, const mxArray **prhs)
{
	const FLOAT *data;
	mwSize size;
	const FLOAT *weights;
	/* Check input arguments */
	if (nrhs < 1)
		mexErrMsgIdAndTxt(MEXFILENAME ":minrhs", "Not enough input arguments.");
	data = (const FLOAT *)mxGetData(prhs[0]);
	if (!ISFULLREALFLOATMATRIX(prhs[0]) || !MATRIX_ISVECTOR(&size, prhs[0]))
		mexErrMsgIdAndTxt(MEXFILENAME ":data", "The input DATA must be a full real " FLOAT_NAME " vector.");
	weights = NULL;
	if (nrhs >= 2 && !mxIsEmpty(prhs[1]))
	{
		if (!ISFULLREALFLOATMATRIX(prhs[1]) || !MATRIX_HASEQUALSIZE(prhs[1], prhs[0]))
			mexErrMsgIdAndTxt(MEXFILENAME ":weights", "The input WEIGHTS must be a %g-by-%g full real " FLOAT_NAME " vector.", (double)mxGetM(prhs[0]), (double)mxGetN(prhs[0]));
		weights = (const FLOAT *)mxGetData(prhs[1]);
	}
	if (nrhs >= 3)
		mexErrMsgIdAndTxt(MEXFILENAME ":maxrhs", "Too many input arguments.");
	if (!CHECKSIZE(size))
		mexErrMsgIdAndTxt(MEXFILENAME ":size", "The inputs specify too large a problem.");
	/* Create output array */
	(void)nlhs;
	plhs[0] = mxCreateNumericMatrix(size, size, FLOAT_CLASS, mxREAL);
	/* Solve problem */
	if (weights != NULL)
		pcdatalsqw((FLOAT *)mxGetData(plhs[0]), data, weights, (UNSIGNED)size);
	else
		pcdatalsq((FLOAT *)mxGetData(plhs[0]), data, (UNSIGNED)size);
}
