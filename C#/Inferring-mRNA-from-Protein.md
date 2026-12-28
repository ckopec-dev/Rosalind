# Rosalind Problem: Inferring mRNA from Protein

## Problem Description
Given an amino acid string, determine how many different mRNA strings could have been translated to produce it.

## Solution Approach
1. Create a mapping of amino acids to their possible codons (triplets)
2. For each amino acid in the protein sequence, multiply the number of possible codons
3. Account for the stop codons (UAG, UAA, UGA) which are represented by '*'
4. Return the result modulo 1,000,000

## C# Implementation

```csharp
using System;
using System.Collections.Generic;

public class InferringMRNAFromProtein
{
    public static void Main()
    {
        // Example usage
        string protein = "MA";
        long result = CountPossibleMRNA(protein);
        Console.WriteLine(result);
    }
    
    public static long CountPossibleMRNA(string protein)
    {
        // Codon mapping: amino acid -> number of possible codons
        Dictionary<char, int> codonCount = new Dictionary<char, int>
        {
            {'A', 4},  // GCA, GCC, GCG, GCU
            {'C', 2},  // UGC, UGU
            {'D', 2},  // GAU, GAC
            {'E', 2},  // GAA, GAG
            {'F', 2},  // UUC, UUU
            {'G', 4},  // GGA, GGC, GGG, GGU
            {'H', 2},  // CAC, CAU
            {'I', 3},  // AUU, AUC, AUA
            {'K', 2},  // AAA, AAG
            {'L', 6},  // UUA, UUG, CUU, CUC, CUA, CUG
            {'M', 1},  // AUG
            {'N', 2},  // AAU, AAC
            {'P', 4},  // CCA, CCC, CCU, CCG
            {'Q', 2},  // CAA, CAG
            {'R', 6},  // CGA, CGC, CGG, CGU, AGA, AGG
            {'S', 6},  // UCA, UCC, UCG, UCU, AGC, AGU
            {'T', 4},  // ACA, ACC, ACG, ACU
            {'V', 4},  // GUA, GUC, GUG, GUU
            {'W', 1},  // UGG
            {'Y', 2},  // UAC, UAU
            {'*', 3}   // UAG, UAA, UGA (stop codons)
        };
        
        long result = 1;
        const int MOD = 1000000;
        
        // For each amino acid in the protein sequence
        foreach (char aminoAcid in protein)
        {
            if (codonCount.ContainsKey(aminoAcid))
            {
                result = (result * codonCount[aminoAcid]) % MOD;
            }
        }
        
        // Multiply by 3 for the stop codons
        result = (result * 3) % MOD;
        
        return result;
    }
}
```

## Explanation

The solution works by:

1. **Codon Count Mapping**: Each amino acid has a specific number of possible codons that can encode it. For example, Alanine (A) can be encoded by 4 different codons: GCA, GCC, GCG, and GCU.

2. **Multiplication Principle**: Since each position in the mRNA sequence is independent, we multiply the number of possibilities for each amino acid in the protein sequence.

3. **Stop Codons**: The problem asks for the number of possible mRNA strings that could have produced the given protein. We must account for the fact that any of the three stop codons (UAG, UAA, UGA) could end the translation, so we multiply by 3 at the end.

4. **Modular Arithmetic**: Since the answer can be very large, we take the result modulo 1,000,000 as required.

## Example
For protein sequence "MA":
- M (Methionine) has 1 possible codon
- A (Alanine) has 4 possible codons  
- Stop codon contributes 3 possibilities

Total = 1 × 4 × 3 = 12

The time complexity is O(n) where n is the length of the protein string, and space complexity is O(1).