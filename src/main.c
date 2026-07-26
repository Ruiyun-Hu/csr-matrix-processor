/*
CSR Matrix Engine

Author: Ruiyun Hu

A compressed sparse row (CSR) matrix implementation supporting:

- set cell
- swap cells
- row copy
- column copy
- row swap
- column swap
- arithmetic operations
- matrix comparison
*/

#include <stdio.h>
#include <stdlib.h>
#include <assert.h>
#include <string.h>

/* #DEFINE'S -----------------------------------------------------------------*/
#define SDELIM "==STAGE %d============================\n"   // stage delimiter
#define THEEND "==THE END============================\n"    // end message

#define MTXDIM "%dx%d\n"                // matrix dimensions input format

/* TYPE DEFINITIONS ----------------------------------------------------------*/
// Compressed Sparse Row (CSR) matrix representation
typedef struct {
    int  rows;       // number of rows in this matrix
    int  cols;       // number of columns in this matrix
    int  nnz;        // number of stored non-zeros values in this matrix
    int  cap;        // matrix capacity to hold non-zero values
    int* vals;       // non-zero values in this matrix
    int* cidx;       // column indices of non-zero values, in row-major order
    int* rptr;       // row pointers
} CSRMatrix_t;

// Create a triplet variable used to store each row, column and value
typedef struct {
    int r, c, v; 
} Triplet_t;

/* INTERFACE FUNCTIONS FOR WORKING WITH CSR MATRICES -------------------------*/
CSRMatrix_t*  csr_matrix_create(int, int);
void          csr_matrix_free(CSRMatrix_t*);

/* FUNCTION PROTOTYPES -------------------------------------------------------*/
// Stage 0
int   read_matrix_block_into_csr(CSRMatrix_t *A);
void  csr_build_from_triples(CSRMatrix_t *A, Triplet_t *arr, int n);
void  csr_clear_values(CSRMatrix_t *A);
int   csr_all_vals_0_9(const CSRMatrix_t *A);
void  csr_print(const CSRMatrix_t *A);
int   cmp_triplet(const void *a, const void *b);

// Stage 1
void csr_set_value(CSRMatrix_t*, int r, int c, int v);
void csr_swap_cells(CSRMatrix_t*, int r1, int c1, int r2, int c2);
void csr_multiply(CSRMatrix_t*, int factor);
void csr_add(CSRMatrix_t*, int addend);
void stage1_apply_instruction(CSRMatrix_t *A, const char *dem);

// Stage 2
void csr_copy_row(CSRMatrix_t*, int r1, int r2);
void csr_copy_col(CSRMatrix_t*, int c1, int c2);
void csr_swap_row(CSRMatrix_t*, int r1, int r2);
void csr_swap_col(CSRMatrix_t*, int c1, int c2);
void csr_delete_row(CSRMatrix_t *A, int r);
void stage2_apply_instruction(CSRMatrix_t *A, const char *dem);

// Helper functions
int  csr_equal(const CSRMatrix_t *A, const CSRMatrix_t *B);
void print_state_pair(const CSRMatrix_t *A, const CSRMatrix_t *B);

/* WHERE IT ALL HAPPENS ------------------------------------------------------*/
int main(void) {
    int stage=0, rows, cols;
    printf(SDELIM, stage++);                      // print Stage 0 header
    assert(scanf(MTXDIM, &rows, &cols) == 2);       // assert matrix dimensions
    CSRMatrix_t* A = csr_matrix_create(rows,cols);// create initial matrix of 0s
    CSRMatrix_t* B = csr_matrix_create(rows,cols);// create target matrix of 0s

    // Stage 0
    // Creat matrix A and B due to the input
    read_matrix_block_into_csr(A);
    read_matrix_block_into_csr(B);

    printf("Initial matrix: %dx%d, nnz=%d\n", A->rows, A->cols, A->nnz);
    csr_print(A);
    printf("-------------------------------------\n");
    printf("Target matrix: %dx%d, nnz=%d\n", B->rows, B->cols, B->nnz);
    csr_print(B);

    // Stage 1
    printf(SDELIM, stage++);    
    // Creat a string array to store the input(the matrix)
    // line by line                  
    char buf[256], pending_line[256];
    int has_pending = 0;
    int steps = 0;
    // Conduct all fit manipulations
    while (!has_pending && fgets(buf, sizeof(buf), stdin)) {
        // Create a pointer to the string
        char *p = buf; 
        // Detect the first letter, if not required, break the loop
        if (*p == 'r' || *p == 'R' || *p == 'c' || *p == 'C') {
            // Record the manipulation which should appear in stage 2
            strcpy(pending_line, p);
            has_pending = 1;
            break;
        }
        printf("INSTRUCTION %s", p);
        // Conduct all the manipulations
        stage1_apply_instruction(A, p);
        steps += 1;
        print_state_pair(A, B);
        if (csr_equal(A, B)) {
            printf("-------------------------------------\n");
            printf("TA-DAA!!! SOLVED IN %d STEP(S)!\n", steps);
            printf(THEEND);
            // Free the two matrixes
            csr_matrix_free(A); 
            csr_matrix_free(B);
        }
    }

    // Stage 2
    printf(SDELIM, stage++); 
    // If a stage 2 demand appears in stage 1, 
    // has_pending exists                  
    if (has_pending) {
        printf("INSTRUCTION %s", pending_line);
        // Conduct manipulations
        stage2_apply_instruction(A, pending_line);
        steps += 1;
        print_state_pair(A, B);
        if (csr_equal(A, B)) {
            printf("-------------------------------------\n");
            printf("TA-DAA!!! SOLVED IN %d STEP(S)!\n", steps);
            printf(THEEND);
            csr_matrix_free(A); csr_matrix_free(B);
            return 0;
        }
        has_pending = 0;
    }
    // Still get the input
    while (fgets(buf, sizeof(buf), stdin)) {
        char *p = buf; 
        printf("INSTRUCTION %s", p);
        stage2_apply_instruction(A, p);
        steps += 1;
        print_state_pair(A, B);
        if (csr_equal(A, B)) {
            printf("-------------------------------------\n");
            printf("TA-DAA!!! SOLVED IN %d STEP(S)!\n", steps);
            printf(THEEND);
            csr_matrix_free(A); csr_matrix_free(B);
            return 0;
        }
    }
    printf(THEEND);
    csr_matrix_free(A);
    csr_matrix_free(B);
    return 0;
    // algorithms are fun
}

// Create an empty CSR  matrix of nrows rows and ncols columns
CSRMatrix_t *csr_matrix_create(int nrows, int ncols) {
    assert(nrows >= 0 && ncols >= 0);   // check matrix dimensions
    // allocate memory for this matrix
    CSRMatrix_t *A = (CSRMatrix_t*)malloc(sizeof(CSRMatrix_t));
    assert(A!=NULL);            // check if memory was allocated
    A->rows = nrows;            // set number of rows in the matrix
    A->cols = ncols;            // set number of columns in the matrix
    A->nnz  = 0;                // initialize with no non-zero values
    A->cap  = 0;                // initialize capacity to no non-zero values
    A->vals = NULL;             // no values to store...
    A->cidx = NULL;             // so there is no need to store column indices
    // allocate array to store row pointers
    A->rptr = (int*)malloc((size_t)(A->rows+1)*sizeof(int));
    assert(A->rptr!=NULL);
    for (int i = 0; i <= A->rows; i++) {    // no values, so initialize ...
        A->rptr[i] = 0;                     // ... all row pointers to zeros
    }
    return A;
}

// Free input CSR matrix A
void csr_matrix_free(CSRMatrix_t *A) {
    assert(A!=NULL);
    free(A->vals);      // free matrix values
    free(A->cidx);      // free column indices
    free(A->rptr);      // free row pointers
    free(A);            // free matrix
}

// Stage 0

// This function clears the content of the matrix but preserves
// the basic structure 
void csr_clear_values(CSRMatrix_t *A) {
    if (!A) {
        return;
    }
    // Clear the value
    free(A->vals); 
    free(A->cidx);
    // Make the pointer to the NULL pointer
    A->vals = NULL;
    A->cidx = NULL;
    A->nnz = 0;
    A->cap = 0;
    for (int i = 0; i <= A->rows; i++) {
        A->rptr[i] = 0;
    }
}

// The function uses the array which consists of all triples to
// form a CSR matrix
void csr_build_from_triples(CSRMatrix_t *A, Triplet_t *arr, int n) {
    // First sort the array, as the input may not follow the rule
    // of arranging them in ascending order by row, 
    // and then from left to right by column
    qsort(arr, n, sizeof(Triplet_t), cmp_triplet);
    int m = 0;
    // In case of value of 0 in the array 
    for (int i = 0; i < n; i++) {
        if (arr[i].v == 0) {
            continue;
        }
        arr[m] = arr[i];
        m++;
    }
    // Make the initial matrix
    csr_clear_values(A);
    // If all 0 value, return as the initial form
    if (m == 0) {
        return;
    }
    // Allocate memory for values and column indexes
    A->vals = malloc(m * sizeof(int));
    A->cidx = malloc(m * sizeof(int));
    // Store into the CSR matrix one by one
    for (int i = 0; i < m; i++) {
        A->vals[i] = arr[i].v;
        A->cidx[i] = arr[i].c;
    }
    // The same for the rptr to record the number of
    // non-zero values in each row
    for (int i = 0; i < m; i++) {
        A->rptr[arr[i].r + 1]++;
    }
    // Add together
    for (int r = 1; r <= A->rows; r++) {
        A->rptr[r] += A->rptr[r-1];
    }
    A->nnz = A->cap = m;
}

// The function creates an array using all the triplet inputs, and
// read them into a CSR matrix using the helper function above
int read_matrix_block_into_csr(CSRMatrix_t *A) {
    char *p = malloc(256);
    // Set a random but apporximately enough capacity
    int cap = 64, n = 0;
    Triplet_t *arr = malloc((size_t)cap * sizeof(Triplet_t));
    while(fgets(p, 256, stdin)) { 
        // As soon as detect the "#", stop scanning
        if (*p == '#') {
            break;
        }
        int r, c, v;
        if (sscanf(p, "%d,%d,%d", &r, &c, &v) == 3) {
            // If not enough space, realloc
            if (n >= cap) {
                cap *= 2;
                arr = realloc(arr, (size_t)cap * sizeof(Triplet_t));
            }
            arr[n] = (Triplet_t){r,c,v};
            n++;
        }
    }
    // Build the matrix through the array
    csr_build_from_triples(A, arr, n);
    free(arr);
    return n;
}

// The function judges whether the value in each group of point
// is between 0 and 9
int csr_all_vals_0_9(const CSRMatrix_t *A) {
    for (int i = 0; i < A->nnz; i++) {
        if (A->vals[i] < 1 || A->vals[i] > 9) {
            return 0;
        }
    }
    return 1;
}

// The function prints the matrix as a required format, including
// the case of value between 0 and 9 as well as the value beyond
// the arrange
void csr_print(const CSRMatrix_t *A) {
    // Define the small case
    int small = (A->rows <= 35 && A->cols <= 35) && csr_all_vals_0_9(A);
    if (small) {
        for (int r = 0; r < A->rows; r++) {
            printf("[");
            int s = A->rptr[r], e = A->rptr[r + 1], k = s;
            // Print the matrix row by row using the row pointer to
            // print the non-zero value correctly
            for (int c = 0; c < A->cols; c++) {
                if (k < e && A->cidx[k] == c) {
                    putchar('0' + A->vals[k]); 
                    k++;
                }
                else {
                    printf(" ");
                }
            }
            printf("]\n");
        }
    } else {
        // The case that isn't small
        for(int r = 0; r < A->rows; r++) {
            int s = A->rptr[r], e = A->rptr[r+1];
            for (int k = s; k < e; k++) {
                printf("(%d,%d)=%d\n", r, A->cidx[k], A->vals[k]);
            }     
        }
    }
}

// The function compares two variables by the way it defines itself, 
// using for the "qsort" function.
int cmp_triplet(const void *a, const void *b) {
    const Triplet_t *x = (const Triplet_t*)a;
    const Triplet_t *y = (const Triplet_t*)b;
    // Arrange first by the row, and secondly the column
    if (x->r != y->r) {
        return x->r - y->r;
    }
    return x->c - y->c;
}

// Stage 1

// The function receives the information of a point, including the row index, 
// column index and the value, aiming to replace the original value in the
// index with the new value
void csr_set_value(CSRMatrix_t *A, int r, int c, int v) {
    int s = A->rptr[r], e = A->rptr[r + 1];
    for (int k = s; k < e; k++){
        // First, discussing the case that the original value isn't 0
        if (A->cidx[k] == c){
            // In this case, there also exist two situation
            // Firstly, the new value is 0
            if (v == 0) {
                for (int j = k + 1; j < A->nnz; j++){
                    // All the values in "vals" and "cidx" need to move
                    // "left" for one unit, regarded as eliminating the original
                    // value
                    A->vals[j - 1] = A->vals[j];
                    A->cidx[j - 1] = A->cidx[j];
                }
                // Reudcing one in both "nnz" and each element in "rptr"
                A->nnz -= 1;
                for (int rr = r + 1; rr <= A->rows; rr++) {
                    A->rptr[rr] -= 1;
                }
                // Secondly, the new value isn't 0, directly replaces
            } else {
                A->vals[k] = v;
            }
            return; 
        }
    }
    // Secondly, if the original value is 0, and also if the new value
    // is also 0, directly returns as no changes needed
    if (v == 0) {
        return;
    }
    // Last, while the original value is 0, but the new value is not 0
    // New space for the new value
    A->vals = realloc(A->vals,(A->nnz+1)*sizeof(int));
    A->cidx = realloc(A->cidx,(A->nnz+1)*sizeof(int));
    // As "e" represents the numbers of non-zero value in row "r"
    int pos = e;
    // Before entering the row before, the new value needs to compare its
    // column index with the other values' column index to confirm its final
    // position, assuming to start from the last index in the row
    while (pos > s && A->cidx[pos-1] > c) {
        pos -= 1;
    }
    // After confirming, make a position for the new value, as all values
    // move "right" for one index, also starting from the end ensuring no
    // values are covered
    for (int j = A->nnz; j > pos; j--) {
        A->vals[j] = A->vals[j - 1];
        A->cidx[j] = A->cidx[j - 1];
    }
    // Replace
    A->vals[pos] = v; 
    A->cidx[pos] = c;
    A->nnz += 1;
    for (int rr = r + 1; rr <= A->rows; rr++) {
        A->rptr[rr] += 1;
    }
}

// The function receives two groups of indexes and exchange the two values
void csr_swap_cells(CSRMatrix_t *A, int r1, int c1, int r2, int c2) {
    // Create two storing variables for values
    int v1 = 0, v2 = 0;
    int s1 = A->rptr[r1], e1 = A->rptr[r1 + 1];
    // Find the value of the first position
    for (int k = s1; k < e1; k++) {
        if (A->cidx[k] == c1) {
            v1 = A->vals[k];
        }
    }
    int s2 = A->rptr[r2], e2 = A->rptr[r2 + 1];
    // Second
    for (int k = s2; k < e2; k++) {
        if (A->cidx[k] == c2) {
            v2 = A->vals[k];
        }
    }
    // Respectively set the value to another position
    csr_set_value(A,r1,c1,v2);
    csr_set_value(A,r2,c2,v1);
}

// The function enables all the non-zero values in the matrix
// multiply a factor
void csr_multiply(CSRMatrix_t *A, int factor) {
    for (int i = 0; i < A->nnz; i++) {
        A->vals[i] *= factor;
    }
}

// The function enables all the non-zero values in the matrix
// add a value respectively
void csr_add(CSRMatrix_t *A, int addend) {
    for (int i = 0; i < A-> nnz; i++) {
        A->vals[i] += addend;
    }
}

// The function contains all possible manipulation the matrix may 
// encounter at stage 1, with each conducting proper plan
void stage1_apply_instruction(CSRMatrix_t *A, const char *dem) {
    // Identify the first letter as the demand variety
    char t = dem[0];
    if (t == 's') {
        int r, c, v;
        // Scan from the third character, skipping the letter and 
        // the punctuation marks
        sscanf(dem + 2, "%d,%d,%d", &r, &c, &v);
        csr_set_value(A, r, c, v);
    } else if (t == 'S') {
        int r1, c1, r2, c2;
        sscanf(dem + 2, "%d,%d,%d,%d", &r1, &c1, &r2, &c2);
        csr_swap_cells(A, r1, c1, r2, c2);
    } else if (t == 'm') {
        int v;
        sscanf(dem + 2, "%d", &v);
        csr_multiply(A, v);
    } else if (t == 'a') {
        int v;
        sscanf(dem + 2, "%d", &v);
        csr_add(A, v);
    }
}

// Stage 2

// The function can copy all the values in the first row 
// to the second row one by one
void csr_copy_row(CSRMatrix_t *A, int r1, int r2) {
    int s = A->rptr[r2], e = A->rptr[r2 + 1], len = e - s;
    // Delete the second row
    for (int j = e; j < A->nnz; j++) {
        A->vals[j - len] = A->vals[j];
        A->cidx[j - len] = A->cidx[j];
    }
    A->nnz -= len;
    for (int rr = r2 + 1; rr <= A->rows; rr++) {
        A->rptr[rr] -= len;
    }
    int s1 = A->rptr[r1], e1 = A->rptr[r1 + 1],l1 = e1 - s1;
    if (l1 == 0) {
        return;
    }
    // New space
    A->vals = realloc(A->vals, (A->nnz + l1) * sizeof(int));
    A->cidx = realloc(A->cidx, (A->nnz + l1) * sizeof(int));
    int pos = A->rptr[r2 + 1];
    for (int j = A->nnz - 1; j >= pos; j--) {
        // Move all the values after row 2 "right" to make new space
        // for values in r1
        A->vals[j + l1] = A->vals[j];
        A->cidx[j + l1] = A->cidx[j];
    }
    for (int i = 0; i < l1; i++) {
        // Copy one by one
        A->vals[pos + i] = A->vals[s1 + i];
        A->cidx[pos + i] = A->cidx[s1 + i];
    }
    A->nnz += l1;
    for(int rr = r2 + 1; rr <= A->rows; rr++) {
        A->rptr[rr] += l1;
    }
}

// The function can copy all the values from column 1 to 
// column two one by one
void csr_copy_col(CSRMatrix_t *A, int c1, int c2) {
    // Start from the first row to the last one
    for (int r = 0; r < A->rows; r++) {
        int v = 0;
        int s = A->rptr[r], e = A->rptr[r + 1];
        for (int k = s; k < e; k++) {
            // If find the corresponding index, store and break
            if (A->cidx[k] == c1){ 
                v = A->vals[k]; 
                break; 
            }
        }
        // Set the value in column 2 to the column 1 in the same row
        csr_set_value(A,r,c2,v); 
    }
}

// The function swap every value in two rows one by one
void csr_swap_row(CSRMatrix_t *A, int r1, int r2) {
    if (r1 == r2) {
        return;
    }
    int s1 = A->rptr[r1], e1 = A->rptr[r1 + 1];
    int s2 = A->rptr[r2], e2 = A->rptr[r2 + 1];
    int l1 = e1 - s1, l2 = e2 - s2;
    // Create new space for storing potential new values
    Triplet_t *t1 = malloc((size_t)(l1 + (l1 == 0)) * sizeof(Triplet_t));
    Triplet_t *t2 = malloc((size_t)(l2 + (l2 == 0)) * sizeof(Triplet_t));
    for (int i = 0; i < l1; i++) {
        // Store the same value and column index but another row index
        t1[i] = (Triplet_t){r2, A->cidx[s1 + i], A->vals[s1 + i]};
    }
    for (int i = 0; i < l2; i++) {
        t2[i] = (Triplet_t){r1, A->cidx[s2 + i], A->vals[s2 + i]};
    }
    // Delete two original rows
    csr_delete_row(A, r1);
    csr_delete_row(A, r2);
    for (int i = 0; i < l1; i++) {
        csr_set_value(A, t1[i].r, t1[i].c, t1[i].v);
    }
    for (int i = 0; i < l2; i++) {
        csr_set_value(A, t2[i].r, t2[i].c, t2[i].v);
    }
    // Free the memory
    free(t1); 
    free(t2);
}

// The function swaps each value in two columns one by one
void csr_swap_col(CSRMatrix_t *A, int c1, int c2) {
    for (int r = 0; r < A->rows; r++) {
        // Store the two values in each row
        int v1 = 0, v2 = 0;
        int s = A->rptr[r], e = A->rptr[r + 1];
        for (int i = s; i < e; i++) {
            // Once matched, store
            if (A->cidx[i] == c1) {
                v1 = A->vals[i];
            }
            if (A->cidx[i] == c2) {
                v2 = A->vals[i];
            }
        }
        csr_set_value(A, r, c1, v2);
        csr_set_value(A, r, c2, v1);
    }
}

// The function delete all the non-zero values in a specified row
void csr_delete_row(CSRMatrix_t *A, int r) {
    int s = A->rptr[r];
    int e = A->rptr[r + 1];
    int len = e - s; 
    // No need if all 0
    if (len == 0) {
        return;  
    }
    // All values after the row move "left"
    for (int j = e; j < A->nnz; j++) {
        A->vals[j - len] = A->vals[j];
        A->cidx[j - len] = A->cidx[j];
    }
    A->nnz -= len;
    for (int rr = r + 1; rr <= A->rows; rr++) {
        A->rptr[rr] -= len;
    }
}

// The function contains all the possible manipulations in Stage 2,
// including those have appeared in stage 1 before
void stage2_apply_instruction(CSRMatrix_t *A, const char *dem) {
    char t = dem[0];
    if (t == 'r') {
        int r1, r2;
        sscanf(dem + 2, "%d, %d", &r1, &r2);
        csr_copy_row(A, r1, r2);
    } else if (t == 'c') {
        int c1, c2;
        sscanf(dem + 2, "%d, %d", &c1, &c2);
        csr_copy_col(A, c1, c2);
    } else if (t == 'R') {
        int r1, r2;
        sscanf(dem + 2, "%d, %d", &r1, &r2);
        csr_swap_row(A, r1, r2);
    } else if (t == 'C') {
        int c1, c2;
        sscanf(dem + 2, "%d, %d", &c1, &c2);
        csr_swap_col(A, c1, c2);
    } else if (t == 's') {
        int r, c, v;
        sscanf(dem + 2, "%d,%d,%d", &r, &c, &v);
        csr_set_value(A, r, c, v);
    } else if (t == 'S') {
        int r1, c1, r2, c2;
        sscanf(dem + 2, "%d,%d,%d,%d", &r1, &c1, &r2, &c2);
        csr_swap_cells(A, r1, c1, r2, c2);
    } else if (t == 'm') {
        int v;
        sscanf(dem + 2, "%d", &v);
        csr_multiply(A, v);
    } else if (t == 'a') {
        int v;
        sscanf(dem + 2, "%d", &v);
        csr_add(A, v);
    }
}

// Judge
// The function analyse two matrices and determine whether they
// are the same
int csr_equal(const CSRMatrix_t *A, const CSRMatrix_t *B) {
    // Firstly, check all the normal variables
    if (A->rows != B->rows || A->cols != B->cols || A->nnz != B->nnz) {
        return 0;
    }
    // Second, check the number of non-zero values in each row
    for (int r = 0; r < A->rows; r++) {
        int s1 = A->rptr[r], e1 = A->rptr[r+1];
        int s2 = B->rptr[r], e2 = B->rptr[r+1];
        if ((e1 - s1) != (e2 - s2)) {
            return 0;
        }
        // Last, check whether the non-zero values are in the same column
        // index and have the same values
        for (int i = 0; i < e1 - s1; i++) {
            if (A->cidx[s1 + i] != B->cidx[s2 + i]) {
                return 0;
            }
            if (A->vals[s1 + i] != B->vals[s2 + i]) {
                return 0;
            }
        }
    }
    return 1;
}

// The function can print in the way that the assignment asks, 
// including the header and the content
void print_state_pair(const CSRMatrix_t *A, const CSRMatrix_t *B) {
    printf("Current matrix: %dx%d, nnz=%d\n", A->rows, A->cols, A->nnz);
    csr_print(A);
    printf("Target matrix: %dx%d, nnz=%d\n", B->rows, B->cols, B->nnz);
    csr_print(B);
}
