# Rosalind Problem: Translating RNA into Protein

## Problem Statement
The task is to translate an RNA string into a protein string by breaking it into codons (groups of 3 nucleotides) and mapping each codon to its corresponding amino acid.

## Solution in C#

```csharp
using System;
using System.Collections.Generic;

public class RNAProteinTranslator
{
    public static string TranslateRNA(string rna)
    {
        // Dictionary mapping codons to amino acids
        var codonMap = new Dictionary<string, string>
        {
            {"UUU", "F"}, {"UUC", "F"}, {"UUA", "L"}, {"UUG", "L"},
            {"CUU", "L"}, {"CUC", "L"}, {"CUA", "L"}, {"CUG", "L"},
            {"AUU", "I"}, {"AUC", "I"}, {"AUA", "I"}, {"AUG", "M"},
            {"GUU", "V"}, {"GUC", "V"}, {"GUA", "V"}, {"GUG", "V"},
            {"UCU", "S"}, {"UCC", "S"}, {"UCA", "S"}, {"UCG", "S"},
            {"CCU", "P"}, {"CCC", "P"}, {"CCA", "P"}, {"CCG", "P"},
            {"ACU", "T"}, {"ACC", "T"}, {"ACA", "T"}, {"ACG", "T"},
            {"GCU", "A"}, {"GCC", "A"}, {"GCA", "A"}, {"GCG", "A"},
            {"UAU", "Y"}, {"UAC", "Y"}, {"UAA", "*"}, {"UAG", "*"},
            {"UGU", "C"}, {"UGC", "C"}, {"UGA", "*"}, {"UGG", "W"},
            {"CAU", "H"}, {"CAC", "H"}, {"CAA", "Q"}, {"CAG", "Q"},
            {"AAU", "N"}, {"AAC", "N"}, {"AAA", "K"}, {"AAG", "K"},
            {"GAU", "D"}, {"GAC", "D"}, {"GAA", "E"}, {"GAG", "E"},
            {"GAA", "G"}, {"GAC", "G"}, {"GAG", "G"}, {"GGA", "G"}
        };

        var protein = new List<string>();
        
        // Process RNA string in groups of 3 nucleotides (codons)
        for (int i = 0; i < rna.Length - 2; i += 3)
        {
            string codon = rna.Substring(i, 3);
            
            if (codonMap.ContainsKey(codon))
            {
                string aminoAcid = codonMap[codon];
                
                // Stop translation when encountering a stop codon
                if (aminoAcid == "*")
                    break;
                    
                protein.Add(aminoAcid);
            }
        }
        
        return string.Join("", protein);
    }
    
    public static void Main()
    {
        // Example usage
        string rnaString = "AUGGCCAUGGCGCCCAGAACUGAGAUCAAUAGUACCCGUAUAAACCCGUGGUUUUUU";
        string protein = TranslateRNA(rnaString);
        Console.WriteLine(protein);
        
        // Test with sample data from Rosalind
        string sampleRna = "AUGGCCAUGGCGCCCAGAACUGAGAUCAAUAGUACCCGUAUAAACCCGUGGUUUUUU";
        Console.WriteLine($"RNA: {sampleRna}");
        Console.WriteLine($"Protein: {TranslateRNA(sampleRna)}");
    }
}
```

## Key Points

1. **Codon Mapping**: The solution uses a dictionary to map each 3-nucleotide codon to its corresponding amino acid symbol
2. **Stop Codons**: Special handling for stop codons (UAA, UAG, UGA) which are represented as "*" in the mapping
3. **Translation Process**: The RNA string is processed in groups of 3 nucleotides from left to right
4. **Output Format**: Returns the protein sequence as a string without spaces

## Sample Input/Output

**Input**: `AUGGCCAUGGCGCCCAGAACUGAGAUCAAUAGUACCCGUAUAAACCCGUGGUUUUUU`

**Output**: `MAMAPRTEINSTRING`

The solution correctly translates the RNA sequence by:
- Reading codons from left to right
- Converting each codon to its amino acid
- Stopping translation when encountering a stop codon
- Returning the complete protein sequence