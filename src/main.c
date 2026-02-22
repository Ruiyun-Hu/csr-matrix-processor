#include <stdio.h>
#include <stdlib.h>
#include <assert.h>
#include <string.h>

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
