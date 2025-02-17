
/* This file is subject to Mozilla Public License.
   See LICENSE.txt for details. */

/* $Id: estqzvlsqmex.c f79e25226c3d 2014-05-08 12:12:29 +0300 aha $ */

/* Last updated: Feb 21, 2014
   Copyright (c) 2014 Antti Hakkinen */

#include <math.h>
#include <mex.h>

/***************************************
  Configuration
 **************************************/

#define MEXFILENAME "estqzvlsq"

typedef double FLOAT;
#define FLOAT_CLASS mxDOUBLE_CLASS
#define FLOAT_NAME "double"

/***************************************
  Estimator function
 **************************************/

typedef struct {
	FLOAT lower;
	mwSize index;
} PAIR;

#define HEAP_DEFINE(_PREFIX, _TYPE, _SIZE, _LESS) \
	\
	static \
	void \
	_PREFIX ## _sink(_TYPE *x, _SIZE i, _SIZE n) \
	{ \
		_TYPE t; \
		_SIZE j; \
		t = x[i-1]; \
		while ((j = 2*i)+1 <= n) \
		{ \
			if (_LESS(x[j-1], x[(j+1)-1])) \
				++j; \
			if (!_LESS(t, x[j-1])) \
				goto done; \
			x[i-1] = x[j-1]; \
			i = j; \
		} \
		if (j <= n) \
		{ \
			if (!_LESS(t, x[j-1])) \
				goto done; \
			x[i-1] = x[j-1]; \
			i = j; \
		} \
	done: \
		x[i-1] = t; \
	} \
	\
	static \
	void \
	_PREFIX ## _make(_TYPE *x, _SIZE n) \
	{ \
		_SIZE i; \
		for (i = n/2; i > 0; --i) \
			_PREFIX ## _sink(x, i, n); \
	}

#define HEAP_LESS(x, y) ((x).lower < (y).lower)
HEAP_DEFINE(heap, PAIR, mwSize, HEAP_LESS)

#ifdef HAVE_ROUND
# define ROUND(x) (round((x)))
#else
# define ROUND(x) (floor((x) + .5))
#endif

static
FLOAT
estqzvlsq(FLOAT *residual, PAIR *heap, const FLOAT *data, const FLOAT *weights, mwSize size, FLOAT mulb, FLOAT muub)
{
	FLOAT sumwxx, sumwkx, sumwkk, k;
	mwSize i;
	FLOAT upper, lower, muhat, sumsqs;
	FLOAT mymuhat, mysumsqs;
	/* Check empty problem */
	if (size < 1)
	{
		*residual = mxGetNaN();
		return mxGetNaN();
	}
	/* Process inputs */
	sumwxx = sumwkx = sumwkk = 0.;
	for (i = 0; i < size; ++i)
	{
		sumwxx += weights[i] * data[i] * data[i];
		k = ROUND(fabs(data[i]) / muub);
		sumwkx += weights[i] * k * fabs(data[i]);
		sumwkk += weights[i] * k * k;
		heap[i].lower = fabs(data[i]) / (k + .5);
		heap[i].index = i;
	}
	heap_make(heap, size);
	/* Compute solution in the first segment */
	upper = muub;
	lower = heap->lower;
	if (lower < mulb)
		lower = mulb;
	muhat = sumwxx / sumwkx;
	if (muhat < lower)
		muhat = lower;
	else if (muhat > upper)
		muhat = upper;
	sumsqs = (sumwxx / muhat - (sumwkx + sumwkx)) / muhat + sumwkk;
	/* Iterate */
	while (lower > mulb)
	{
		/* Update heap */
		i = heap->index;
		k = ROUND(fabs(data[i]) / heap->lower + .5);
		heap->lower = fabs(data[i]) / (k + .5);
		heap_sink(heap, 1, size);
		/* Update running sums */
		sumwkx += weights[i] * fabs(data[i]);
		sumwkk += weights[i] * (k + k) - weights[i];
		/* Compute solution in this segment */
		upper = lower;
		lower = heap->lower;
		if (lower < mulb)
			lower = mulb;
		mymuhat = sumwxx / sumwkx;
		if (mymuhat < lower)
			mymuhat = lower;
		else if (mymuhat > upper)
			mymuhat = upper;
		mysumsqs = (sumwxx / mymuhat - (sumwkx + sumwkx)) / mymuhat + sumwkk;
		/* Update solution */
		if (mysumsqs < sumsqs)
		{
			muhat = mymuhat;
			sumsqs = mysumsqs;
		}
	}
	/* Return */
	*residual = sumsqs / (double)size;
	return muhat;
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

#define ISFULLREALFLOATSCALAR(arg) \
	(!mxIsSparse((arg)) && !mxIsComplex((arg)) && mxGetNumberOfElements((arg)) == 1)

static
FLOAT
clampmu(FLOAT value, FLOAT upper)
{
	if (value < 0.)
		return 0.;
	else if (value > upper)
		return upper;
	else
		return value;
}

void
mexFunction(int nlhs, mxArray **plhs, int nrhs, const mxArray **prhs)
{
	const FLOAT *data;
	mwSize size;
	const FLOAT *weights;
	FLOAT muub, mulb;
	PAIR *scratch;
	FLOAT muhat, cost;
	mwSize i;
	/* Check input arguments */
	if (nrhs < 4)
		mexErrMsgIdAndTxt(MEXFILENAME ":minrhs", "Not enough input arguments.");
	data = (const FLOAT *)mxGetData(prhs[0]);
	if (!ISFULLREALFLOATMATRIX(prhs[0]) || !MATRIX_ISVECTOR(&size, prhs[0]))
		mexErrMsgIdAndTxt(MEXFILENAME ":data", "The input DATA must be a full real " FLOAT_NAME " vector.");
	weights = NULL;
	if (!mxIsEmpty(prhs[1]))
	{
		if (!ISFULLREALFLOATMATRIX(prhs[1]) || !MATRIX_HASEQUALSIZE(prhs[1], prhs[0]))
			mexErrMsgIdAndTxt(MEXFILENAME ":weights", "The input WEIGHTS must be a %g-by-%g full real " FLOAT_NAME " vector.", (double)mxGetM(prhs[0]), (double)mxGetN(prhs[0]));
		weights = (const FLOAT *)mxGetData(prhs[1]);
	}
	if (!ISFULLREALFLOATSCALAR(prhs[2]))
		mexErrMsgIdAndTxt(MEXFILENAME ":mulb", "The input MULB must be a full real " FLOAT_NAME " scalar.");
	if (!ISFULLREALFLOATSCALAR(prhs[3]))
		mexErrMsgIdAndTxt(MEXFILENAME ":muub", "The input MUUB must be a full real " FLOAT_NAME " scalar.");
	muub = clampmu(*(const FLOAT *)mxGetData(prhs[3]), mxGetInf());
	mulb = clampmu(*(const FLOAT *)mxGetData(prhs[2]), muub);
	if (nrhs >= 5)
		mexErrMsgIdAndTxt(MEXFILENAME ":maxrhs", "Too many input arguments.");
	/* Solve problem */
	if (weights != NULL)
		scratch = (PAIR *)mxMalloc(size * sizeof(*scratch));
	else
	{
		/* Allocate space */
		scratch = (PAIR *)mxMalloc(size * sizeof(*scratch) + size * sizeof(*weights));
		/* Fill in ones for weights */
		weights = (FLOAT *)&scratch[size];
		for (i = 0; i < size; ++i)
			((FLOAT *)weights)[i] = 1.;
	}
	muhat = estqzvlsq(&cost, scratch, data, weights, size, mulb, muub);
	mxFree(scratch);
	/* Create outputs */
	(void)nlhs;
	plhs[0] = mxCreateNumericMatrix(1, 1, FLOAT_CLASS, mxREAL);
	*(FLOAT *)mxGetData(plhs[0]) = muhat;
	plhs[1] = mxCreateNumericMatrix(1, 1, FLOAT_CLASS, mxREAL);
	*(FLOAT *)mxGetData(plhs[1]) = cost;
}
