#include "stdlib.h"
#include "stdio.h"
#include "assert.h"
#include "math.h"
#include "time.h"

#define RIDGE_LAMBDA 0.05f
#define SYSTEM_MATRIX_DIMENSIONS 121

typedef struct {
    int numberOfRows, numberOfColumns;
    double ** data;
}matrix_t;

void allocateMatrixMemory(matrix_t* matrix);
void freeMatrixMemory(matrix_t* matrix);
void matrix_calculate_transpose(matrix_t* matrix, matrix_t* transposedMatrix);
void matrix_calculate_product(matrix_t* matrixA, matrix_t* matrixB);
void matrix_calculate_sum(matrix_t* matrixA, matrix_t* matrixB);
void matrix_calculate_inverse(matrix_t* matrix, matrix_t * invertedMatrix);

void matrix_print_formated(matrix_t* matrixToPrint);
void matrix_generate_ridge(matrix_t* identityMatrix, float ridgeLambda);

double randfrom(double min, double max);
static void swap_rows(matrix_t* matrix, int row1, int row2);

int main(void){
    srand (time ( NULL));

    matrix_t original,transposed,ridge,inverted,vector,originalBackup,vectorBackup;

    
    original.numberOfColumns = SYSTEM_MATRIX_DIMENSIONS;
    original.numberOfRows = SYSTEM_MATRIX_DIMENSIONS;
    allocateMatrixMemory(&original);

    originalBackup.numberOfColumns = SYSTEM_MATRIX_DIMENSIONS;
    originalBackup.numberOfRows = SYSTEM_MATRIX_DIMENSIONS;
    allocateMatrixMemory(&originalBackup);

  
    for (int i = 0; i < original.numberOfRows; i++){
        for (int j = 0; j < original.numberOfRows; j++){
            original.data[i][j] = randfrom(0.0f, 1024.0f);
            originalBackup.data[i][j] = original.data[i][j];
        }
    }

    transposed.numberOfColumns = original.numberOfRows;
    transposed.numberOfRows = original.numberOfColumns;
    allocateMatrixMemory(&transposed);

    matrix_calculate_transpose(&original,&transposed);

    
    matrix_calculate_product(&transposed,&original);
    

    ridge.numberOfColumns = transposed.numberOfColumns;
    ridge.numberOfRows = transposed.numberOfRows;
    allocateMatrixMemory(&ridge);

    matrix_generate_ridge(&ridge,RIDGE_LAMBDA);
    

    matrix_calculate_sum(&original,&ridge);
    

    matrix_calculate_inverse(&original, &inverted);
  

    vector.numberOfRows = SYSTEM_MATRIX_DIMENSIONS;
    vector.numberOfColumns = 1;
    allocateMatrixMemory(&vector);

    vectorBackup.numberOfRows = SYSTEM_MATRIX_DIMENSIONS;
    vectorBackup.numberOfColumns = 1;
    allocateMatrixMemory(&vectorBackup);

    for(int i = 0; i < vector.numberOfRows; i++){
        vector.data[i][0] = randfrom(0.0f, 1024.0f);
        vectorBackup.data[i][0] = vector.data[i][0];
    }

    printf("Original Value\r\n");   
    matrix_print_formated(&vector);

    matrix_calculate_product(&transposed,&vector);

    matrix_calculate_product(&inverted,&vector);
   
    matrix_calculate_product(&originalBackup,&vector);
    printf("Reconstructed Value\r\n");
    matrix_print_formated(&vector);

    printf("Error Vector\r\n");

    for(int i = 0; i < vector.numberOfRows; i++){
        printf("|%lf|\r\n", (vector.data[i][0] - vectorBackup.data[i][0]));
    }

    freeMatrixMemory(&ridge);
    freeMatrixMemory(&transposed);
    freeMatrixMemory(&original);
    freeMatrixMemory(&inverted);
    freeMatrixMemory(&vector);
    freeMatrixMemory(&originalBackup);
    freeMatrixMemory(&vectorBackup);

    return 0;
}

double randfrom(double min, double max) {
    double range = (max - min); 
    double div = RAND_MAX / range;
    return min + (rand() / div);
}

void allocateMatrixMemory(matrix_t* matrix) {//This name is a bad fit

   matrix->data = (double**)malloc(matrix->numberOfRows*sizeof(double*));

  for(int i = 0; i < matrix->numberOfRows; i++) {
    matrix->data[i] = (double*)calloc(matrix->numberOfColumns, sizeof(double));
  }

}

void freeMatrixMemory(matrix_t* matrix) {
  for(int i = 0; i < matrix->numberOfRows; i++) {
    free(matrix->data[i]);
  }
  free(matrix->data);
}

void matrix_calculate_transpose(matrix_t* matrix, matrix_t* transposedMatrix){
  
    for(int i = 0;  i < matrix->numberOfRows; i++){
        for(int j = 0; j < matrix->numberOfColumns; j++ ){
            transposedMatrix->data[j][i] = matrix->data[i][j];
        }
    }

}

void matrix_calculate_product(matrix_t* matrixA, matrix_t* matrixB){
    if(matrixA->numberOfColumns != matrixB->numberOfRows){
        assert(0);
    }

    matrix_t resultMatrix;
    resultMatrix.numberOfRows = matrixA->numberOfRows;
    resultMatrix.numberOfColumns = matrixB->numberOfColumns;

    allocateMatrixMemory(&resultMatrix);

    for(int m=0; m<matrixA->numberOfRows; m++) {
        for(int n=0; n<matrixA->numberOfColumns; n++) {
            for(int k=0; k<matrixB->numberOfColumns; k++) {
                resultMatrix.data[m][k] += matrixA->data[m][n] * matrixB->data[n][k];
            }
        }
    }

    freeMatrixMemory(matrixB);
    matrixB->numberOfColumns = resultMatrix.numberOfColumns;
    matrixB->numberOfRows = resultMatrix.numberOfRows;
    matrixB->data = resultMatrix.data;


}

void matrix_calculate_sum(matrix_t* matrixA, matrix_t* matrixB){
    if(matrixA->numberOfRows != matrixB->numberOfRows || matrixA->numberOfColumns != matrixB->numberOfColumns) {
        printf("Matrices are incompatable for addition, no action performed.\n");
        assert(0);
    }
    for(int i=0; i<matrixA->numberOfRows; i++) {
        for(int j=0; j<matrixA->numberOfColumns; j++) {
            matrixA->data[i][j] = matrixA->data[i][j] + matrixB->data[i][j];
        }
    }

}
    
void matrix_calculate_inverse(matrix_t* matrix, matrix_t * invertedMatrix){

    matrix_t augmentedMatrix;
    augmentedMatrix.numberOfRows = matrix->numberOfRows;
    augmentedMatrix.numberOfColumns = 2 * (matrix->numberOfRows);
    allocateMatrixMemory(&augmentedMatrix);

    for (int i = 0; i < matrix->numberOfRows; i++) {
        for (int j = 0; j < matrix->numberOfRows; j++) {
            augmentedMatrix.data[i][j] = matrix->data[i][j];
        }
        for (int j = 0; j < matrix->numberOfRows; j++) {
            augmentedMatrix.data[i][(matrix->numberOfRows) + j] = (i == j) ? 1.0 : 0.0;
        }
    }

    for (int col = 0; col < matrix->numberOfRows; col++) {
        int pivot = col;
        double best = fabs(augmentedMatrix.data[col][col]);
        for (int r = col + 1; r < matrix->numberOfRows; r++) {
            double v = fabs(augmentedMatrix.data[r][col]);
            if (v > best) {
                best = v;
                pivot = r;
            }
        }
        swap_rows(&augmentedMatrix, col, pivot);

        double piv = augmentedMatrix.data[col][col];
        for (int j = 0; j < 2 * matrix->numberOfRows; j++) {
            augmentedMatrix.data[col][j] /= piv;
        }

        for (int r = 0; r < matrix->numberOfRows; r++) {
            if (r == col) continue;
            double factor = augmentedMatrix.data[r][col];
            for (int j = 0; j < 2 * (matrix->numberOfRows); j++) {
                augmentedMatrix.data[r][j] -= factor * augmentedMatrix.data[col][j];
            }
        }
    }

    invertedMatrix->numberOfRows = matrix->numberOfRows;
    invertedMatrix->numberOfColumns = matrix->numberOfRows;
    allocateMatrixMemory(invertedMatrix);

    for (int i = 0; i < matrix->numberOfRows; i++) {
        for (int j = 0; j < matrix->numberOfRows; j++) {
            invertedMatrix->data[i][j] = augmentedMatrix.data[i][(matrix->numberOfRows) + j];
        }
    }

    freeMatrixMemory(&augmentedMatrix);
}

void matrix_generate_ridge(matrix_t* identityMatrix, float ridgeLambda){
    for(int i = 0; i < identityMatrix->numberOfRows; i++){
        for(int j = 0; j< identityMatrix->numberOfColumns; j++){
            if( i == j){
                identityMatrix->data[i][j] = 1.0f * ridgeLambda;
            }
        }
    }
}

void matrix_print_formated(matrix_t* matrixToPrint){
    for (int i = 0; i < matrixToPrint->numberOfRows; i++){
        printf("|");
        for(int j = 0; j< matrixToPrint->numberOfColumns; j++){
            printf("%lf ",matrixToPrint->data[i][j]); 
        }
        printf("|\n");
    }

    printf("\n");
    
}

static void swap_rows(matrix_t* matrix, int row1, int row2){
    double* tmp = matrix->data[row1];
    matrix->data[row1] = matrix->data[row2];
    matrix->data[row2] = tmp;
}