
/* This file is subject to Mozilla Public License.
   See LICENSE.txt for details. */

/* $Id: pcdataldmex.c f79e25226c3d 2014-05-08 12:12:29 +0300 aha $ */

/* Last updated: Feb 20, 2014
   Copyright (c) 2013-2014 Antti Hakkinen */

#include <mex.h>

/***************************************
  Configuration
 **************************************/

#define MEXFILENAME "pcdatald"

typedef double FLOAT;
#define FLOAT_CLASS mxDOUBLE_CLASS
#define FLOAT_NAME "double"

typedef uint32_T UNSIGNED;
#define UNSIGNED_CLASS mxUINT32_CLASS
#define UNSIGNED_NAME "uint32"

/***************************************
  Functions for unweighted LD
 **************************************/

#define HEAP_DEFINE(_PREFIX, _TYPE, _SIZE, _LESS) \
	\
	static \
	void \
	_PREFIX ## _push(_TYPE *x, _SIZE n, _TYPE t) \
	{ \
		_SIZE j, i; \
		j = n; \
		while (j > 1) \
		{ \
			i = j/2; \
			if (!_LESS(x[i-1], t)) \
				break; \
			x[j-1] = x[i-1]; \
			j = i; \
		} \
		x[j-1] = t; \
	} \
	\
	static \
	_TYPE \
	_PREFIX ## _settop(_TYPE *x, _SIZE n, _TYPE t) \
	{ \
		_SIZE i, j; \
		_TYPE r; \
		i = 1; \
		r = x[i-1]; \
		while ((j = 2*i)+1 <= n) \
		{ \
			if (_LESS(x[j-1], x[(j+1)-1])) \
				++j; \
			x[i-1] = x[j-1]; \
			i = j; \
		} \
		if (j <= n) \
		{ \
			x[i-1] = x[j-1]; \
			i = j; \
		} \
		_PREFIX ## _push(x, i, t); \
		return r; \
	}

#define MAXHEAP_LESS(x, y) ((x) < (y))
HEAP_DEFINE(maxheap, FLOAT, UNSIGNED, MAXHEAP_LESS)

#define MINHEAP_LESS(x, y) ((x) > (y))
HEAP_DEFINE(minheap, FLOAT, UNSIGNED, MINHEAP_LESS)

static
FLOAT
ldpushfirst(FLOAT *residual, FLOAT *maxheap, UNSIGNED *halfsize, FLOAT value)
{
	/* Create heap with single element */
	maxheap[0] = value;
	*halfsize = 1;
	/* Return residual & median */
	*residual = 0.;
	return value;
}

static
FLOAT
ldpusheven(FLOAT *residual, FLOAT *maxheap, FLOAT *minheap, UNSIGNED halfsize, FLOAT value)
{
	/* Update residual & heaps */
	if (value < maxheap[0])
	{
		*residual += maxheap[0] - value;
		value = maxheap_settop(maxheap, halfsize, value);
	}
	else
		*residual += value - maxheap[0];
	minheap_push(minheap, halfsize, value);
	/* Return median */
	return maxheap[0] + .5 * (minheap[0] - maxheap[0]);
}

static
FLOAT
ldpushodd(FLOAT *residual, FLOAT *maxheap, FLOAT *minheap, UNSIGNED *halfsize, FLOAT value)
{
	/* Update residual & heaps */
	if (value > minheap[0])
	{
		*residual += value - minheap[0];
		value = minheap_settop(minheap, *halfsize, value);
		maxheap_push(maxheap, ++*halfsize, value);
	}
	else
	{
		maxheap_push(maxheap, ++*halfsize, value);
		*residual += maxheap[0] - value;
	}
	/* Return median */
	return maxheap[0];
}

static
void
pcdatald(FLOAT *pdata, FLOAT *scratch, const FLOAT *data, UNSIGNED size)
{
	UNSIGNED j;
	FLOAT *maxheap, *minheap;
	FLOAT residual;
	UNSIGNED halfsize, i;
	/* Designate heaps */
	maxheap = &scratch[0];
	minheap = &scratch[(size+1)/2];
	/* Process data */
	for (j = 0; j < size; ++j)
	{
		/* First element */
		pdata[j+j*size] = ldpushfirst(&residual, maxheap, &halfsize, data[j]);
		/* Subsequent elements */
		for (i = j; ++i+1 < size;)
		{
			/* Even item */
			pdata[i+j*size] = ldpusheven(&residual, maxheap, minheap, halfsize, data[i]);
			pdata[j+i*size] = residual;
			/* Move on */
			++i;
			/* Odd item */
			pdata[i+j*size] = ldpushodd(&residual, maxheap, minheap, &halfsize, data[i]);
			pdata[j+i*size] = residual;
		}
		if (i < size)
		{
			/* Last even item */
			pdata[i+j*size] = ldpusheven(&residual, maxheap, minheap, halfsize, data[i]);
			pdata[j+i*size] = residual;
		}
	}
}

/***************************************
  Functions for weighted LD
 **************************************/

typedef struct {
	FLOAT sample, weight;
} FLOAT_PAIR;

#define PAIR_HEAP_DEFINE(_PREFIX, _TYPE, _SIZE, _LESS) \
	\
	static \
	void \
	_PREFIX ## _push(_TYPE *x, _SIZE n, _TYPE t) \
	{ \
		_SIZE j, i; \
		j = n; \
		while (j > 1) \
		{ \
			i = j/2; \
			if (!_LESS(x[i-1], t)) \
				break; \
			x[j-1] = x[i-1]; \
			j = i; \
		} \
		x[j-1] = t; \
	} \
	\
	static \
	_TYPE \
	_PREFIX ## _pop(_TYPE *x, _SIZE n) \
	{ \
		_SIZE i, j; \
		_TYPE t; \
		i = 1; \
		t = x[i-1]; \
		while ((j = 2*i)+1 <= n) \
		{ \
			if (_LESS(x[j-1], x[(j+1)-1])) \
				++j; \
			x[i-1] = x[j-1]; \
			i = j; \
		} \
		_PREFIX ## _push(x, i, x[n-1]); \
		return t; \
	}

#define PAIR_MAXHEAP_LESS(x, y) ((x).sample < (y).sample)
PAIR_HEAP_DEFINE(pair_maxheap, FLOAT_PAIR, UNSIGNED, PAIR_MAXHEAP_LESS)

#define PAIR_MINHEAP_LESS(x, y) ((x).sample > (y).sample)
PAIR_HEAP_DEFINE(pair_minheap, FLOAT_PAIR, UNSIGNED, PAIR_MINHEAP_LESS)

struct ldwcontext {
	FLOAT_PAIR *maxheap, *minheap;
	UNSIGNED maxheapsize, size;
	FLOAT maxheapsumw, sumw;
};

static
FLOAT
ldwpushfirst(FLOAT *residual, struct ldwcontext *context, FLOAT_PAIR item)
{
	/* Push first element to the second heap */ 
	context->minheap[0] = item;
	context->maxheapsize = 0;
	context->size = 1;
	/* Update counters */
	context->maxheapsumw = 0.;
	context->sumw = item.weight;
	/* Return residual & median */
	*residual = 0.;
	return item.sample;
}

/* NB. This returns a median that is combination of two
	least samples that are potential medians. There is a
	possibility that there are more than two such samples, if
	there are zero (or very small) weights. */ 

static
FLOAT
ldwfindmedian(const struct ldwcontext *context)
{
	/* Check if there is a single-valued median */
	if (context->maxheapsumw + context->minheap[0].weight > .5*context->sumw)
		return context->minheap[0].sample;
	/* Nope, return the weighted average of the two items */
	if (context->size - context->maxheapsize > 2 && context->minheap[1].sample > context->minheap[2].sample)
		return (context->minheap[0].weight * context->minheap[0].sample + context->minheap[2].weight * context->minheap[2].sample) / (context->minheap[0].weight + context->minheap[2].weight);
	else
		return (context->minheap[0].weight * context->minheap[0].sample + context->minheap[1].weight * context->minheap[1].sample) / (context->minheap[0].weight + context->minheap[1].weight);
}

static
FLOAT
ldwpushnext(FLOAT *residual, struct ldwcontext *context, FLOAT_PAIR item)
{
	FLOAT oldmedian, median;
	/* Get next element & current median */
	oldmedian = context->minheap[0].sample;
	/* Update counter */
	context->sumw += item.weight;
	/* Insert element to the appropriate heap. After this,
		rotate items such that the median sits again at the top of
		the minimum heap. */
	if (item.sample < oldmedian)
	{
		/* Insert */
		*residual += item.weight * (oldmedian - item.sample);
		context->maxheapsumw += item.weight;
		pair_maxheap_push(context->maxheap, ++context->maxheapsize, item);
		++context->size;
		/* Find median */
		while (context->maxheapsumw >= .5*context->sumw)
		{
			context->maxheapsumw -= context->maxheap[0].weight;
			*residual += context->minheap[0].weight * ((context->minheap[0].sample - oldmedian) - (oldmedian - context->minheap[0].sample));
			item = pair_maxheap_pop(context->maxheap, context->maxheapsize--);
			pair_minheap_push(context->minheap, context->size - context->maxheapsize, item);
		}
		/* Return new median & update residual to use it*/
		median = context->minheap[0].sample;
		*residual += ((context->maxheapsumw + context->minheap[0].weight) - (context->sumw - (context->maxheapsumw + context->minheap[0].weight))) * (median - oldmedian);
	}
	else
	{
		/* Insert */
		*residual += item.weight * (item.sample - oldmedian);
		pair_minheap_push(context->minheap, ++context->size - context->maxheapsize, item);
		/* Find median */
		while (context->maxheapsumw + context->minheap[0].weight < .5*context->sumw)
		{
			context->maxheapsumw += context->minheap[0].weight;
			*residual += context->minheap[0].weight * ((oldmedian - context->minheap[0].sample) - (context->minheap[0].sample - oldmedian));
			item = pair_minheap_pop(context->minheap, context->size - context->maxheapsize++);
			pair_maxheap_push(context->maxheap, context->maxheapsize, item);
		}
		/* Return new median & update residual to use it*/
		median = context->minheap[0].sample;
		*residual += (context->maxheapsumw - (context->sumw - context->maxheapsumw)) * (median - oldmedian);
	}
	return ldwfindmedian(context);
}

static
FLOAT_PAIR 
float_pair(FLOAT sample, FLOAT weight)
{
	FLOAT_PAIR pair;
	pair.sample = sample;
	pair.weight = weight;
	return pair;
}

static
void
pcdataldw(FLOAT *pdata, FLOAT_PAIR *scratch, const FLOAT *data, const FLOAT *weights, UNSIGNED size)
{
	struct ldwcontext context;
	UNSIGNED j;
	FLOAT residual;
	UNSIGNED i;
	/* Designate heaps */
	context.maxheap = &scratch[0];
	context.minheap = &scratch[size];
	/* Fill output */
	for (j = 0; j < size; ++j)
	{
		/* Process first element */
		pdata[j+j*size] = ldwpushfirst(&residual, &context, float_pair(data[j], weights[j]));
		/* Process rest */
		for (i = j; ++i < size;)
		{
			pdata[i+j*size] = ldwpushnext(&residual, &context, float_pair(data[i], weights[i]));
			pdata[j+i*size] = residual;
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
	(!((size_t)(size) > (size_t)(UNSIGNED)-1))

void
mexFunction(int nlhs, mxArray **plhs, int nrhs, const mxArray **prhs)
{
	const FLOAT *data;
	mwSize size;
	const FLOAT *weights;
	FLOAT *scratch;
	FLOAT_PAIR *scratch_pair;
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
	{
		scratch_pair = (FLOAT_PAIR *)mxMalloc(2*size * sizeof(*scratch_pair));
		pcdataldw((FLOAT *)mxGetData(plhs[0]), scratch_pair, data, weights, (UNSIGNED)size);
		mxFree(scratch_pair);
	}
	else
	{
		scratch = (FLOAT *)mxMalloc(size * sizeof(*scratch));
		pcdatald((FLOAT *)mxGetData(plhs[0]), (FLOAT *)scratch, data, (UNSIGNED)size);
		mxFree(scratch);
	}
}
