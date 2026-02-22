# CSR Matrix Engine in C

## Overview

This project implements a Compressed Sparse Row (CSR) matrix engine in C.

It supports dynamic construction of sparse matrices from triplets,
efficient row-based storage, and a set of matrix manipulation operations
including row/column copy, swap, delete, scaling, and element updates.

The system reads two matrices (initial and target) and applies a sequence
of transformation instructions until they match.

## Features

- CSR sparse matrix representation
- Dynamic memory management using malloc/realloc
- Triplet-based matrix construction
- Row and column operations
- Matrix comparison logic
- Multi-stage instruction interpreter
- Optimized printing for small dense-like cases

## Technical Highlights

- Manual memory management
- In-place data shifting
- Row pointer maintenance
- qsort with custom comparator
- Modular system design
- Time/space efficiency tradeoffs

## Project Structure

