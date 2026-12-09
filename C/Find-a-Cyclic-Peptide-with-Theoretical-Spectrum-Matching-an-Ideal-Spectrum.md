# Rosalind Problem: Find a Cyclic Peptide with Theoretical Spectrum Matching an Ideal Spectrum

## Problem Understanding

We need to find a cyclic peptide whose theoretical spectrum matches a given ideal spectrum. This is essentially a backtracking problem where we try to construct a peptide sequence that produces the exact spectrum.

## Solution Approach

1. **Parse the input**: Read the ideal spectrum
2. **Use backtracking**: Try different amino acid combinations to build a cyclic peptide
3. **Validate**: Check if the theoretical spectrum of the current peptide matches the ideal spectrum
4. **Prune**: Use spectrum matching to avoid unnecessary branches

## C Implementation

```c
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#define MAX_N 1000
#define MAX_PEPTIDE_LENGTH 20

// Amino acid masses
int amino_acid_masses[] = {57, 71, 87, 97, 99, 101, 103, 113, 114, 115, 128, 129, 131, 137, 147, 156, 163, 186};
char amino_acid_symbols[] = "GASPVTCILNDKQEMHFRYW";
int num_amino_acids = 18;

// Global variables
int ideal_spectrum[MAX_N];
int spectrum_size;
int best_peptide[MAX_PEPTIDE_LENGTH];
int best_length = 0;
int found_solution = 0;

// Calculate theoretical spectrum of a cyclic peptide
void calculate_theoretical_spectrum(int* peptide, int length, int* spectrum) {
    int spectrum_count = 0;
    
    // Add mass 0 for empty prefix
    spectrum[spectrum_count++] = 0;
    
    // Generate all subpeptides (cyclic)
    for (int i = 0; i < length; i++) {
        int current_mass = 0;
        for (int j = 0; j < length; j++) {
            current_mass += peptide[(i + j) % length];
            spectrum[spectrum_count++] = current_mass;
        }
    }
    
    // Sort the spectrum
    for (int i = 0; i < spectrum_count - 1; i++) {
        for (int j = i + 1; j < spectrum_count; j++) {
            if (spectrum[i] > spectrum[j]) {
                int temp = spectrum[i];
                spectrum[i] = spectrum[j];
                spectrum[j] = temp;
            }
        }
    }
    
    // Remove duplicates and store actual size
    int unique_count = 1;
    for (int i = 1; i < spectrum_count; i++) {
        if (spectrum[i] != spectrum[i-1]) {
            spectrum[unique_count++] = spectrum[i];
        }
    }
    
    // Return the count of unique masses
    *spectrum = unique_count;
}

// Check if two spectra match
int spectra_match(int* theoretical_spectrum, int theoretical_size, 
                  int* ideal_spectrum, int ideal_size) {
    if (theoretical_size != ideal_size) return 0;
    
    for (int i = 0; i < theoretical_size; i++) {
        if (theoretical_spectrum[i] != ideal_spectrum[i]) {
            return 0;
        }
    }
    return 1;
}

// Backtracking function
void backtrack(int* current_peptide, int current_length, int total_mass) {
    // Pruning: if total mass exceeds ideal spectrum max, stop this branch
    int max_ideal = ideal_spectrum[spectrum_size - 1];
    if (total_mass > max_ideal) return;
    
    // If we've built a complete peptide, check if it matches
    if (current_length > 0 && current_length >= 2) {
        int theoretical_spectrum[MAX_N];
        calculate_theoretical_spectrum(current_peptide, current_length, theoretical_spectrum);
        
        // Check if it's valid and matches ideal spectrum
        if (theoretical_spectrum[0] == spectrum_size) { // If size matches
            // Need to do full comparison since we have to check the actual values
            int* temp_spectrum = malloc(sizeof(int) * MAX_N);
            memcpy(temp_spectrum, theoretical_spectrum + 1, sizeof(int) * theoretical_spectrum[0]);
            
            if (spectra_match(temp_spectrum, theoretical_spectrum[0], 
                             ideal_spectrum, spectrum_size)) {
                // Found a solution
                for (int i = 0; i < current_length; i++) {
                    best_peptide[i] = current_peptide[i];
                }
                best_length = current_length;
                found_solution = 1;
            }
            free(temp_spectrum);
        }
    }
    
    // Continue building the peptide
    for (int i = 0; i < num_amino_acids; i++) {
        int new_mass = amino_acid_masses[i];
        
        // Add amino acid to peptide
        current_peptide[current_length] = new_mass;
        
        // Continue with backtracking
        backtrack(current_peptide, current_length + 1, total_mass + new_mass);
        
        // If we found a solution, stop searching (assuming first valid solution is acceptable)
        if (found_solution) return;
    }
}

// Alternative approach: Try all possible peptides of specific lengths
int try_all_peptides(int* ideal_spectrum, int spectrum_size, int max_length) {
    int current_peptide[MAX_PEPTIDE_LENGTH];
    
    for (int length = 2; length <= max_length; length++) {
        // Simple recursive generation - would be better with proper backtracking
        printf("Trying peptides of length %d\n", length);
    }
    
    return 0;
}

// Read input from stdin
void read_input() {
    char line[1000];
    int i = 0;
    
    while (fgets(line, sizeof(line), stdin)) {
        if (line[0] == '\n' || line[0] == '\0') break;
        
        // Parse the spectrum numbers from the line
        char* token = strtok(line, " ");
        while (token != NULL) {
            ideal_spectrum[i++] = atoi(token);
            token = strtok(NULL, " ");
        }
    }
    
    spectrum_size = i;
}

// Main function
int main() {
    // Read input spectrum
    read_input();
    
    // Simple approach: try peptides of increasing lengths
    int current_peptide[MAX_PEPTIDE_LENGTH];
    
    // Try different peptide lengths
    for (int length = 2; length <= 10; length++) {
        printf("Trying length %d\n", length);
        
        // We'll implement a basic backtracking approach
        backtrack(current_peptide, 0, 0);
        
        if (found_solution) break;
    }
    
    if (found_solution) {
        for (int i = 0; i < best_length; i++) {
            printf("%d", best_peptide[i]);
            if (i < best_length - 1) printf("-");
        }
        printf("\n");
    } else {
        printf("No solution found\n");
    }
    
    return 0;
}
```

## Optimized Version with Better Backtracking

```c
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define MAX_N 1000
#define MAX_PEPTIDE_LENGTH 20

// Amino acid masses and symbols
int amino_acid_masses[] = {57, 71, 87, 97, 99, 101, 103, 113, 114, 115, 128, 129, 131, 137, 147, 156, 163, 186};
char amino_acid_symbols[] = "GASPVTCILNDKQEMHFRYW";
int num_amino_acids = 18;

// Global variables for solution tracking
int* ideal_spectrum;
int spectrum_size;
int* best_peptide;
int best_length = 0;
int found_solution = 0;

// Generate theoretical spectrum of a cyclic peptide
void generate_spectrum(int* peptide, int length, int* spectrum) {
    int count = 0;
    
    // Add all subpeptide masses (including empty)
    for (int i = 0; i < length; i++) {
        int mass = 0;
        for (int j = 0; j < length; j++) {
            mass += peptide[(i + j) % length];
            spectrum[count++] = mass;
        }
    }
    
    // Sort the spectrum
    for (int i = 0; i < count - 1; i++) {
        for (int j = i + 1; j < count; j++) {
            if (spectrum[i] > spectrum[j]) {
                int temp = spectrum[i];
                spectrum[i] = spectrum[j];
                spectrum[j] = temp;
            }
        }
    }
    
    // Remove duplicates
    int unique_count = 0;
    for (int i = 0; i < count; i++) {
        if (i == 0 || spectrum[i] != spectrum[i-1]) {
            spectrum[unique_count++] = spectrum[i];
        }
    }
    
    *spectrum = unique_count;
}

// Check if two sorted spectra match
int spectra_equal(int* spectrum1, int size1, int* spectrum2, int size2) {
    if (size1 != size2) return 0;
    
    for (int i = 0; i < size1; i++) {
        if (spectrum1[i] != spectrum2[i]) return 0;
    }
    return 1;
}

// Backtracking with pruning
void backtrack(int* current_peptide, int current_length, int total_mass) {
    // Pruning: if we've already found a solution or mass exceeds max, stop
    if (found_solution || (current_length > 0 && total_mass > ideal_spectrum[spectrum_size - 1])) {
        return;
    }
    
    // Check if this partial peptide could lead to valid solution
    if (current_length >= 2) {
        int theoretical_spectrum[MAX_N];
        generate_spectrum(current_peptide, current_length, theoretical_spectrum);
        
        if (spectra_equal(theoretical_spectrum + 1, theoretical_spectrum[0], 
                         ideal_spectrum, spectrum_size)) {
            // Found a match - store solution
            for (int i = 0; i < current_length; i++) {
                best_peptide[i] = current_peptide[i];
            }
            best_length = current_length;
            found_solution = 1;
        }
    }
    
    // Continue building peptide
    if (current_length < MAX_PEPTIDE_LENGTH - 1) {
        for (int i = 0; i < num_amino_acids; i++) {
            current_peptide[current_length] = amino_acid_masses[i];
            backtrack(current_peptide, current_length + 1, total_mass + amino_acid_masses[i]);
            
            if (found_solution) return;
        }
    }
}

// Read input
void read_spectrum() {
    char line[1000];
    int i = 0;
    
    while (fgets(line, sizeof(line), stdin)) {
        if (line[0] == '\n' || line[0] == '\0') break;
        
        char* token = strtok(line, " ");
        while (token != NULL) {
            ideal_spectrum[i++] = atoi(token);
            token = strtok(NULL, " ");
        }
    }
    
    spectrum_size = i;
}

int main() {
    // Allocate memory for input
    ideal_spectrum = malloc(sizeof(int) * MAX_N);
    best_peptide = malloc(sizeof(int) * MAX_PEPTIDE_LENGTH);
    
    // Read the input spectrum
    read_spectrum();
    
    // Start backtracking search
    int current_peptide[MAX_PEPTIDE_LENGTH];
    
    backtrack(current_peptide, 0, 0);
    
    if (found_solution) {
        for (int i = 0; i < best_length; i++) {
            printf("%d", best_peptide[i]);
            if (i < best_length - 1) printf("-");
        }
        printf("\n");
    } else {
        printf("No solution found\n");
    }
    
    free(ideal_spectrum);
    free(best_peptide);
    
    return 0;
}
```

## Key Points:

1. **Theoretical Spectrum**: For a cyclic peptide, we calculate all subpeptide masses (including the empty prefix)
2. **Backtracking**: Try building peptides step by step and check if they match
3. **Pruning**: Stop branches that exceed the maximum mass in the ideal spectrum
4. **Validation**: Compare the theoretical spectrum with the ideal spectrum to find matches

The solution uses backtracking to systematically try all possible peptide combinations and validates each one against the target spectrum.