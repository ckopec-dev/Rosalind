```c
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define MAX_N 100
#define MAX_L 100
#define INF 1000000

int score[256][256];
int M[MAX_N][MAX_N][MAX_N];
int P[MAX_N][MAX_N][MAX_N];

void init_score_matrix() {
    // Initialize scoring matrix with default values
    for (int i = 0; i < 256; i++) {
        for (int j = 0; j < 256; j++) {
            score[i][j] = -1; // Default gap penalty
        }
    }
    
    // Set match scores (you may need to adjust these based on problem requirements)
    score['A']['A'] = 5;
    score['C']['C'] = 5;
    score['G']['G'] = 5;
    score['T']['T'] = 5;
    
    // Set mismatch scores
    score['A']['C'] = -4;
    score['A']['G'] = -4;
    score['A']['T'] = -4;
    score['C']['A'] = -4;
    score['C']['G'] = -4;
    score['C']['T'] = -4;
    score['G']['A'] = -4;
    score['G']['C'] = -4;
    score['G']['T'] = -4;
    score['T']['A'] = -4;
    score['T']['C'] = -4;
    score['T']['G'] = -4;
    
    // Gap penalties
    for (int i = 0; i < 256; i++) {
        score[i]['-'] = -2;
        score['-'][i] = -2;
    }
}

void print_alignment(char *s1, char *s2, char *s3, int i, int j, int k) {
    if (i == 0 && j == 0 && k == 0) return;
    
    if (P[i][j][k] == 1) {
        print_alignment(s1, s2, s3, i-1, j, k);
        printf("%c", s1[i-1]);
    } else if (P[i][j][k] == 2) {
        print_alignment(s1, s2, s3, i, j-1, k);
        printf("%c", s2[j-1]);
    } else if (P[i][j][k] == 3) {
        print_alignment(s1, s2, s3, i, j, k-1);
        printf("%c", s3[k-1]);
    } else if (P[i][j][k] == 4) {
        print_alignment(s1, s2, s3, i-1, j-1, k);
        printf("%c", s1[i-1]);
    } else if (P[i][j][k] == 5) {
        print_alignment(s1, s2, s3, i-1, j, k-1);
        printf("%c", s1[i-1]);
    } else if (P[i][j][k] == 6) {
        print_alignment(s1, s2, s3, i, j-1, k-1);
        printf("%c", s2[j-1]);
    } else if (P[i][j][k] == 7) {
        print_alignment(s1, s2, s3, i-1, j-1, k-1);
        printf("%c", s1[i-1]);
    }
}

int main() {
    char s1[MAX_L], s2[MAX_L], s3[MAX_L];
    
    // Read input sequences
    scanf("%s %s %s", s1, s2, s3);
    
    int l1 = strlen(s1);
    int l2 = strlen(s2);
    int l3 = strlen(s3);
    
    init_score_matrix();
    
    // Initialize DP table
    for (int i = 0; i <= l1; i++) {
        for (int j = 0; j <= l2; j++) {
            for (int k = 0; k <= l3; k++) {
                M[i][j][k] = -INF;
                P[i][j][k] = 0;
            }
        }
    }
    
    // Base case
    M[0][0][0] = 0;
    
    // Fill DP table
    for (int i = 0; i <= l1; i++) {
        for (int j = 0; j <= l2; j++) {
            for (int k = 0; k <= l3; k++) {
                if (i == 0 && j == 0 && k == 0) continue;
                
                int current_score = M[i][j][k];
                int temp_score;
                
                // Case 1: insert gap in sequence 1
                if (i > 0) {
                    temp_score = M[i-1][j][k] + score[s1[i-1]]['-'];
                    if (temp_score > current_score) {
                        current_score = temp_score;
                        P[i][j][k] = 1;
                    }
                }
                
                // Case 2: insert gap in sequence 2
                if (j > 0) {
                    temp_score = M[i][j-1][k] + score['-'][s2[j-1]];
                    if (temp_score > current_score) {
                        current_score = temp_score;
                        P[i][j][k] = 2;
                    }
                }
                
                // Case 3: insert gap in sequence 3
                if (k > 0) {
                    temp_score = M[i][j][k-1] + score['-'][s3[k-1]];
                    if (temp_score > current_score) {
                        current_score = temp_score;
                        P[i][j][k] = 3;
                    }
                }
                
                // Case 4: match/mismatch in sequences 1 and 2
                if (i > 0 && j > 0) {
                    temp_score = M[i-1][j-1][k] + score[s1[i-1]][s2[j-1]];
                    if (temp_score > current_score) {
                        current_score = temp_score;
                        P[i][j][k] = 4;
                    }
                }
                
                // Case 5: match/mismatch in sequences 1 and 3
                if (i > 0 && k > 0) {
                    temp_score = M[i-1][j][k-1] + score[s1[i-1]][s3[k-1]];
                    if (temp_score > current_score) {
                        current_score = temp_score;
                        P[i][j][k] = 5;
                    }
                }
                
                // Case 6: match/mismatch in sequences 2 and 3
                if (j > 0 && k > 0) {
                    temp_score = M[i][j-1][k-1] + score[s2[j-1]][s3[k-1]];
                    if (temp_score > current_score) {
                        current_score = temp_score;
                        P[i][j][k] = 6;
                    }
                }
                
                // Case 7: match/mismatch in all three sequences
                if (i > 0 && j > 0 && k > 0) {
                    temp_score = M[i-1][j-1][k-1] + score[s1[i-1]][s2[j-1]] + score[s1[i-1]][s3[k-1]];
                    if (temp_score > current_score) {
                        current_score = temp_score;
                        P[i][j][k] = 7;
                    }
                }
                
                M[i][j][k] = current_score;
            }
        }
    }
    
    // Print the highest scoring alignment
    printf("%d\n", M[l1][l2][l3]);
    
    return 0;
}
```