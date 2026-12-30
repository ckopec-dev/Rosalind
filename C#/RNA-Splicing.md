# Rosalind Problem RNA Splicing Solution in C#

## Problem Understanding

RNA splicing involves removing introns (non-coding sequences) from pre-mRNA to form mature mRNA. Given a DNA string and a collection of intron strings, we need to:
1. Transcribe the DNA to RNA 
2. Remove all introns from the RNA sequence
3. Translate the resulting mRNA to protein

## Solution

```csharp
using System;
using System.Collections.Generic;
using System.IO;
using System.Linq;

public class RNASplicing
{
    // Genetic code mapping
    private static readonly Dictionary<string, string> CodonTable = new Dictionary<string, string>
    {
        {"UUU", "F"}, {"UUC", "F"}, {"UUA", "L"}, {"UUG", "L"},
        {"CUU", "L"}, {"CUC", "L"}, {"CUA", "L"}, {"CUG", "L"},
        {"AUU", "I"}, {"AUC", "I"}, {"AUA", "I"}, {"GUU", "V"},
        {"GUC", "V"}, {"GUA", "V"}, {"GUG", "V"}, {"UCU", "S"},
        {"UCC", "S"}, {"UCA", "S"}, {"UCG", "S"}, {"CCU", "P"},
        {"CCC", "P"}, {"CCA", "P"}, {"CCG", "P"}, {"ACU", "T"},
        {"ACC", "T"}, {"ACA", "T"}, {"ACG", "T"}, {"GCU", "A"},
        {"GCC", "A"}, {"GCA", "A"}, {"GCG", "A"}, {"UAU", "Y"},
        {"UAC", "Y"}, {"UGU", "C"}, {"UGC", "C"}, {"UGG", "W"},
        {"UAA", "*"}, {"UAG", "*"}, {"UGA", "*"}
    };

    public static string Solve(string dnaSequence, List<string> introns)
    {
        // Transcribe DNA to RNA (replace T with U)
        string rna = dnaSequence.Replace('T', 'U');
        
        // Remove all introns from the RNA sequence
        foreach (string intron in introns)
        {
            rna = rna.Replace(intron, "");
        }
        
        // Translate RNA to protein
        return TranslateRNA(rna);
    }

    private static string TranslateRNA(string rna)
    {
        List<string> proteins = new List<string>();
        
        // Process RNA in groups of 3 nucleotides (codons)
        for (int i = 0; i < rna.Length - 2; i += 3)
        {
            if (i + 2 >= rna.Length) break;
            
            string codon = rna.Substring(i, 3);
            
            // Check if codon exists in our table
            if (CodonTable.ContainsKey(codon))
            {
                string protein = CodonTable[codon];
                
                // Stop translation at stop codon
                if (protein == "*")
                    break;
                    
                proteins.Add(protein);
            }
        }
        
        return string.Join("", proteins);
    }

    public static void Main(string[] args)
    {
        // Example usage with sample data
        string dnaSequence = "ATGGTCTACATAGCTGACAAACAGCACGTAGCAATCGGTCGAATCTCGAGAGGCATATGGTCACATGATCGGTCGAGCGTGTTTCAAAGTTTGCGCCTAG";
        List<string> introns = new List<string>
        {
            "ATCGGTCGAA",
            "ATCGGTCGAGCGTGT"
        };

        string result = Solve(dnaSequence, introns);
        Console.WriteLine(result);
        
        // For actual Rosalind input, you would read from file
        /*
        string[] lines = File.ReadAllLines("rosalind_splc.txt");
        string dnaSequence = lines[0];
        List<string> introns = new List<string>();
        
        for (int i = 1; i < lines.Length; i++)
        {
            introns.Add(lines[i]);
        }
        
        string result = Solve(dnaSequence, introns);
        Console.WriteLine(result);
        */
    }
}
```

## Explanation

### Key Steps:

1. **Transcription**: Convert DNA to RNA by replacing all 'T' with 'U'
2. **Splicing**: Remove each intron from the RNA sequence using string replacement
3. **Translation**: Break RNA into codons (groups of 3 nucleotides) and translate using the genetic code table

### Algorithm Details:

- The genetic code dictionary maps 3-nucleotide codons to amino acids
- Stop codons (* symbol) terminate translation
- Process RNA sequence in steps of 3 nucleotides
- Handle edge cases like incomplete codons at the end

### Time Complexity: 
O(n + m × k) where n is DNA length, m is number of introns, and k is average intron length

### Space Complexity:
O(n + m × k) for storing the RNA sequence and introns

This solution handles the core requirements of the RNA splicing problem and can be easily adapted to read input from Rosalind's formatted files.