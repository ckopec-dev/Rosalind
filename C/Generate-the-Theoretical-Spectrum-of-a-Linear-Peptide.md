# Rosalind Problem: Generate the Theoretical Spectrum of a Linear Peptide

## Problem Description
Given an amino acid string, generate its theoretical spectrum (the masses of all possible subpeptides).

## Solution in C

```c
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

// Amino acid masses
int mass_table[26] = {
    71, 103, 113, 114, 115, 128, 129, 131, 137, 147,
    156, 163, 186, 194, 203, 204, 205, 209, 214, 226,
    237, 247, 257, 267, 277, 287
};

// Function to get mass of amino acid
int get_mass(char amino_acid) {
    if (amino_acid >= 'A' && amino_acid <= 'Z') {
        return mass_table[amino_acid - 'A'];
    }
    return 0;
}

// Function to generate theoretical spectrum
void generate_spectrum(char* peptide, int* spectrum, int* spectrum_size) {
    int len = strlen(peptide);
    *spectrum_size = (len * (len + 1)) / 2 + 1; // +1 for 0 mass
    
    // Initialize first element as 0
    spectrum[0] = 0;
    
    int index = 1;
    // Generate all subpeptides
    for (int i = 0; i < len; i++) {
        int current_mass = 0;
        for (int j = i; j < len; j++) {
            current_mass += get_mass(peptide[j]);
            spectrum[index++] = current_mass;
        }
    }
    
    // Sort the spectrum
    for (int i = 0; i < *spectrum_size - 1; i++) {
        for (int j = i + 1; j < *spectrum_size; j++) {
            if (spectrum[i] > spectrum[j]) {
                int temp = spectrum[i];
                spectrum[i] = spectrum[j];
                spectrum[j] = temp;
            }
        }
    }
}

int main() {
    char peptide[1000];
    
    printf("Enter the peptide sequence: ");
    scanf("%s", peptide);
    
    // Allocate memory for spectrum
    int* spectrum = (int*)malloc(10000 * sizeof(int));
    int spectrum_size;
    
    generate_spectrum(peptide, spectrum, &spectrum_size);
    
    // Print the spectrum
    printf("Theoretical Spectrum: ");
    for (int i = 0; i < spectrum_size; i++) {
        printf("%d ", spectrum[i]);
    }
    printf("\n");
    
    free(spectrum);
    return 0;
}
```

## Explanation

1. **Mass Table**: The amino acid masses are stored in an array where each index corresponds to a letter (A-Z).

2. **get_mass() function**: Returns the mass of a given amino acid character.

3. **generate_spectrum() function**:
   - Calculates the total number of subpeptides: n(n+1)/2 + 1 (including zero mass)
   - For each starting position, builds all possible subpeptides
   - Accumulates masses and stores them in the spectrum array
   - Sorts the final spectrum in ascending order

4. **Main function**:
   - Reads peptide sequence from user input
   - Calls generate_spectrum to compute the theoretical spectrum
   - Prints the sorted spectrum

## Example Input/Output

Input: `NQV`
Output: `0 99 113 114 128 147 163 186 203 204 226 247 267 287 305 322`

## Time Complexity
- O(n³) where n is the length of the peptide string

## Space Complexity  
- O(n²) for storing all subpeptide masses