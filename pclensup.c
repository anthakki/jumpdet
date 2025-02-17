
/* This file is subject to Mozilla Public License.
   See LICENSE.txt for details. */

/* $Id: pclensupmex.c 232c51bc6d4e 2014-05-07 12:03:17 +0300 aha $ */

/* Last updated: Feb 21, 2014
   Copyright (c) 2013-2014 Antti Hakkinen */

#include <mex.h>

/***************************************
  Configuration
 **************************************/

#define MEXFILENAME "pclensup"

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
void
pclensup(UNSIGNED *plens, FLOAT *costs, FLOAT *scratch, const FLOAT *pdata, UNSIGNED size, UNSIGNED order)
{
	FLOAT *colmuhats, *colcosts;
	UNSIGNED i, iz, j, newiz, s;
	FLOAT mymuhat, mycost;
	/* Check empty problem */
	if (size < 1 || order < 1)
		return;
	/* Designate scratch arrays */
	colmuhats = &scratch[0];
	colcosts = &scratch[size];
	/* Fill in first column */
	plens[0] = 1;
	colmuhats[0] = pdata[0];
	colcosts[0] = 0.;
	for (i = 1; i < size; ++i)
	{
		plens[i] = i+1;
		colmuhats[i] = pdata[i];
		colcosts[i] = pdata[i*size];
	}
	costs[0] = colcosts[size-1];
	/* Rest of the columns */
	iz = 0;
	for (j = 1; j < size; ++j)
	{
		/* Update column */
		newiz = size;
		for (i = size; --i > iz;)
		{
			/* Default to no solution */
			colmuhats[i] = mxGetNaN();
			colcosts[i] = mxGetInf();
			/* Try different splits */
			for (s = iz; s < i-1; ++s)
			{
				/* Is infeasible? */
				mymuhat = pdata[i+(s+1)*size];
				if (!(mymuhat > colmuhats[s]))
					continue;
				/* Is no better? */
				mycost = colcosts[s] + pdata[(s+1)+i*size];
				if (!(mycost < colcosts[i]))
					continue;
				/* Store solution (best this far) */
				colmuhats[i] = mymuhat;
				colcosts[i] = mycost;
				plens[i+j*size] = i-s;
				newiz = i;
			}
			/* Handle special case s=i-1 */
			{
				/* Is infeasible? */
				mymuhat = pdata[i+i*size];
				if (!(mymuhat > colmuhats[s]))
					continue;
				/* Is no better? */
				mycost = colcosts[s];
				if (!(mycost < colcosts[i]))
					continue;
				/* Store solution */
				colmuhats[i] = mymuhat;
				colcosts[i] = mycost;
				plens[i+j*size] = 1;
				newiz = i;
			}
		}
		/* Store result */
		costs[j] = colcosts[size-1];
		/* Try early exit */
		if (!(newiz < size))
		{
			/* Fill in costs */
			while (++j < order)
				costs[j] = mxGetInf();
			/* Done */
			break;
		}
		iz = newiz;
	}
}

/***************************************
  MEX interface
 **************************************/

#define ISFULLREALFLOATMATRIX(arg) \
	(!mxIsSparse((arg)) && !mxIsComplex((arg)) && mxGetClassID((arg)) == FLOAT_CLASS)

#define ISFULLREALFLOATSCALAR(arg) \
	(!mxIsSparse((arg)) && !mxIsComplex((arg)) && mxGetNumberOfElements((arg)) == 1)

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
	const FLOAT *pdata;
	mwSize size, order;
	FLOAT *scratch;
	/* Check input arguments */
	if (nrhs < 1)
		mexErrMsgIdAndTxt(MEXFILENAME ":minrhs", "Not enough input arguments.");
	pdata = (const FLOAT *)mxGetData(prhs[0]);
	size = mxGetM(prhs[0]);
	if (!ISFULLREALFLOATMATRIX(prhs[0]) || !(mxGetN(prhs[0]) == size))
		mexErrMsgIdAndTxt(MEXFILENAME ":pdata", "The input PDATA must be a full real " FLOAT_NAME " square matrix.");
	order = size;
	if (nrhs >= 2 && !mxIsEmpty(prhs[1]))
	{
		if (!ISFULLREALFLOATSCALAR(prhs[1]))
			mexErrMsgIdAndTxt(MEXFILENAME ":order", "The input ORDER must be a full real " FLOAT_NAME " scalar.");
		order = (mwSize)clamporder(*(const FLOAT *)mxGetData(prhs[1]), size);
	}
	if (nrhs >= 3)
		mexErrMsgIdAndTxt(MEXFILENAME ":maxrhs", "Too many input arguments.");
	if (!CHECKSIZE(size))
		mexErrMsgIdAndTxt(MEXFILENAME ":size", "The inputs specify too large a problem.");
	/* Create outputs */
	(void)nlhs;
	plhs[0] = mxCreateNumericMatrix(size, order, UNSIGNED_CLASS, mxREAL);
	plhs[1] = mxCreateNumericMatrix(1, order, FLOAT_CLASS, mxREAL);
	/* Solve problem */
	scratch = (FLOAT *)mxMalloc(2 * size * sizeof(*scratch));
	pclensup((UNSIGNED *)mxGetData(plhs[0]), (FLOAT *)mxGetData(plhs[1]), scratch, pdata, (UNSIGNED)size, (UNSIGNED)order);
	mxFree(scratch);
}
