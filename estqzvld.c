
/* This file is subject to Mozilla Public License.
   See LICENSE.txt for details. */

/* $Id: estqzvldmex.c 7bdb6219d6bc 2014-08-12 15:32:26 +0300 aha $ */

/* Last updated: Aug 12, 2014
   Copyright (c) 2014 Antti Hakkinen */

#include <math.h>
#include <mex.h>

/***************************************
  Configuration
 **************************************/

#define MEXFILENAME "estqzvd"

typedef double FLOAT;
#define FLOAT_CLASS mxDOUBLE_CLASS
#define FLOAT_NAME "double"

/***************************************
  Estimator function
 **************************************/

typedef struct {
	FLOAT key;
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
	} \
	static \
	void \
	_PREFIX ## _sort(_TYPE *x, _SIZE n) \
	{ \
		_SIZE i; \
		_TYPE t; \
		_PREFIX ## _make(x, n); \
		for (i = n; i-- > 1;) \
		{ \
			t = x[i]; \
			x[i] = x[0]; \
			x[0] = t; \
			_PREFIX ## _sink(x, 1, i); \
		} \
	}

#define HEAP_LESS(x, y) ((x).key < (y).key)
HEAP_DEFINE(heap, PAIR, mwSize, HEAP_LESS)

#ifdef HAVE_ROUND
# define ROUND(x) (round((x)))
#else
# define ROUND(x) (floor((x) + .5))
#endif

/* NB. There's some room to improve this, but that's left
	for exercise... */

static
FLOAT
findsolution(FLOAT *sumads, const PAIR *list, const FLOAT *data, const FLOAT *weights, mwSize size, FLOAT mulb, FLOAT muub, FLOAT listsumwx)
{
	FLOAT cumwx, sumwx, sumwk, wx;
	mwSize i;
	FLOAT invmedian, residual;
	/* Find median */
	sumwk = sumwx = cumwx = 0.;
	for (i = 0;; ++i)
	{
		wx = weights[list[i].index]*data[list[i].index];
		cumwx += wx;
		if (cumwx >= .5 * listsumwx)
			goto foundmedian;
	}
	for (;; ++i)
	{
		wx = weights[list[i].index]*data[list[i].index];
		cumwx += wx;
foundmedian:
		sumwx += wx;
		sumwk += wx * list[i].key;
		if (cumwx > .5 * listsumwx)
			break;
	}
	invmedian = sumwk / sumwx;
	/* Clamp */
	if (1. / invmedian < mulb)
		invmedian = 1. / mulb;
	else if (1. / invmedian > muub)
		invmedian = 1. / muub;
	/* Compute residual */
	residual = 0.;
	for (i = 0; i < size; ++i)
	{
		wx = weights[list[i].index] * data[list[i].index];
		residual += wx * fabs(invmedian - list[i].key);
	}
	/* Return */
	*sumads = residual;
	return 1. / invmedian;
}

static
FLOAT
estqzvld(FLOAT *residual, PAIR *heap, PAIR *list, const FLOAT *data, const FLOAT *weights, mwSize size, FLOAT mulb, FLOAT muub)
{
	mwSize tail, i;
	FLOAT listsumwx, k, upper, lower, muhat, sumads;
	mwSize j;
	FLOAT newkey, mymuhat, mysumads;
	/* Process inputs */
	tail = 0;
	listsumwx = 0.;
	for (i = 0; i < size; ++i)
		if (data[i] != 0.)
		{
			listsumwx += weights[i] * data[i];
			k = ROUND(fabs(data[i]) / muub);
			heap[tail].key = fabs(data[i]) / (k + .5);
			heap[tail].index = i;
			list[tail].key = k / fabs(data[i]);
			list[tail].index = i;
			++tail;
		}
	/* Check empty problem */
	if (tail < 1)
	{
		*residual = mxGetNaN();
		return mxGetNaN();
	}
	/* Sort data */
	heap_make(heap, tail);
	heap_sort(list, tail);
	/* Compute solution in the first segment */
	upper = muub;
	lower = heap->key;
	if (lower < mulb)
		lower = mulb;
	muhat = findsolution(&sumads, list, data, weights, tail, lower, upper, listsumwx);
	/* Iterate */
	while (lower > mulb)
	{
		/* Update heap */
		i = heap->index;
		k = ROUND(fabs(data[i]) / heap->key + .5);
		heap->key = fabs(data[i]) / (k + .5);
		heap_sink(heap, 1, tail);
		/* Update list */
		for (j = 0;; ++j)
			if (list[j].index == i)
				break;
		newkey = k / fabs(data[i]);
		for (; j+1 < tail && newkey > list[j+1].key; ++j)
			list[j] = list[j+1];
		list[j].key = newkey;
		list[j].index = i;
		/* Compute solution in this segment */
		upper = lower;
		lower = heap->key;
		if (lower < mulb)
			lower = mulb;
		mymuhat = findsolution(&mysumads, list, data, weights, tail, lower, upper, listsumwx);
		/* Update solution */
		if (mysumads < sumads)
		{
			muhat = mymuhat;
			sumads = mysumads;
		}
	}
	/* Return */
	*residual = sumads / (double)size;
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
		scratch = (PAIR *)mxMalloc(2*size * sizeof(*scratch));
	else
	{
		/* Allocate space */
		scratch = (PAIR *)mxMalloc(2*size * sizeof(*scratch) + size * sizeof(*weights));
		/* Fill in ones for weights */
		weights = (FLOAT *)&scratch[2*size];
		for (i = 0; i < size; ++i)
			((FLOAT *)weights)[i] = 1.;
	}
	muhat = estqzvld(&cost, scratch, &scratch[size], data, weights, size, mulb, muub);
	mxFree(scratch);
	/* Create outputs */
	(void)nlhs;
	plhs[0] = mxCreateNumericMatrix(1, 1, FLOAT_CLASS, mxREAL);
	*(FLOAT *)mxGetData(plhs[0]) = muhat;
	plhs[1] = mxCreateNumericMatrix(1, 1, FLOAT_CLASS, mxREAL);
	*(FLOAT *)mxGetData(plhs[1]) = cost;
}
