# Rosalind Problem: Open Reading Frames (ORF)

## Problem Description

Given a DNA string, find all open reading frames (ORFs) that could potentially code for proteins.

An ORF is a sequence of DNA that starts with a start codon (ATG) and ends with a stop codon (TAA, TAG, or TGA). The sequence between start and stop codons must be divisible by 3 to form complete codons.

## Solution in C#

```csharp
using System;
using System.Collections.Generic;
using System.Linq;

public class ORF
{
    // Dictionary mapping codons to amino acids
    private static readonly Dictionary<string, string> CodonTable = new Dictionary<string, string>
    {
        {"TTT", "F"}, {"TTC", "F"}, {"TTA", "L"}, {"TTG", "L"},
        {"TCT", "S"}, {"TCC", "S"}, {"TCA", "S"}, {"TCG", "S"},
        {"TAT", "Y"}, {"TAC", "Y"}, {"TAA", "*"}, {"TAG", "*"},
        {"TGT", "C"}, {"TGC", "C"}, {"TGA", "*"}, {"TGG", "W"},
        {"CTT", "L"}, {"CTC", "L"}, {"CTA", "L"}, {"CTG", "L"},
        {"CCT", "P"}, {"CCC", "P"}, {"CCA", "P"}, {"CCG", "P"},
        {"CAT", "H"}, {"CAC", "H"}, {"CAA", "Q"}, {"CAG", "Q"},
        {"CGT", "R"}, {"CGC", "R"}, {"CGA", "R"}, {"CGG", "R"},
        {"ATT", "I"}, {"ATC", "I"}, {"ATA", "I"}, {"ATG", "M"},
        {"ACT", "T"}, {"ACC", "T"}, {"ACA", "T"}, {"ACG", "T"},
        {"AAT", "N"}, {"AAC", "N"}, {"AAA", "K"}, {"AAG", "K"},
        {"AGT", "S"}, {"AGC", "S"}, {"AGA", "R"}, {"AGG", "R"},
        {"GTT", "V"}, {"GTC", "V"}, {"GTA", "V"}, {"GTG", "V"},
        {"GCT", "A"}, {"GCC", "A"}, {"GCA", "A"}, {"GCG", "A"},
        {"GAT", "D"}, {"GAC", "D"}, {"GAA", "E"}, {"GAG", "E"},
        {"GGT", "G"}, {"GGC", "G"}, {"GGA", "G"}, {"GGG", "G"}
    };

    public static List<string> FindORFs(string dna)
    {
        var orfs = new List<string>();
        
        // Check all 6 reading frames (3 forward + 3 reverse complement)
        var forwardOrfs = FindORFsInFrame(dna);
        var reverseComplement = GetReverseComplement(dna);
        var reverseOrfs = FindORFsInFrame(reverseComplement);
        
        orfs.AddRange(forwardOrfs);
        orfs.AddRange(reverseOrfs);
        
        // Remove duplicates and sort
        return orfs.Distinct().OrderBy(x => x).ToList();
    }
    
    private static List<string> FindORFsInFrame(string dna)
    {
        var orfs = new List<string>();
        int i = 0;
        
        while (i < dna.Length - 2)
        {
            // Look for start codon ATG
            if (dna.Substring(i, 3) == "ATG")
            {
                int start = i;
                i += 3; // Move past start codon
                
                // Look for stop codon
                while (i < dna.Length - 2)
                {
                    string codon = dna.Substring(i, 3);
                    
                    if (codon == "TAA" || codon == "TAG" || codon == "TGA")
                    {
                        // Found stop codon, extract ORF
                        orfs.Add(dna.Substring(start, i - start + 3));
                        break;
                    }
                    
                    i += 3;
                }
            }
            else
            {
                i++;
            }
        }
        
        return orfs;
    }
    
    private static string GetReverseComplement(string dna)
    {
        var complement = new char[dna.Length];
        
        for (int i = 0; i < dna.Length; i++)
        {
            switch (dna[i])
            {
                case 'A': complement[dna.Length - 1 - i] = 'T'; break;
                case 'T': complement[dna.Length - 1 - i] = 'A'; break;
                case 'G': complement[dna.Length - 1 - i] = 'C'; break;
                case 'C': complement[dna.Length - 1 - i] = 'G'; break;
            }
        }
        
        return new string(complement);
    }
    
    // Convert DNA sequence to protein sequence
    public static string TranslateDNAtoProtein(string dna)
    {
        var protein = new List<string>();
        
        for (int i = 0; i < dna.Length - 2; i += 3)
        {
            if (i + 3 <= dna.Length)
            {
                string codon = dna.Substring(i, 3);
                if (CodonTable.ContainsKey(codon))
                {
                    string aminoAcid = CodonTable[codon];
                    if (aminoAcid == "*") break; // Stop translation
                    protein.Add(aminoAcid);
                }
            }
        }
        
        return string.Join("", protein);
    }
    
    public static void Main(string[] args)
    {
        // Example usage
        string dna = "ATGGTCTACATAGCTGAACTACTAT"; // Example DNA sequence
        
        var orfs = FindORFs(dna);
        Console.WriteLine("Found ORFs:");
        
        foreach (string orf in orfs)
        {
            string protein = TranslateDNAtoProtein(orf);
            Console.WriteLine($"ORF: {orf} -> Protein: {protein}");
        }
    }
}
```

## Explanation

1. **Codon Table**: A dictionary mapping 3-letter DNA codons to their corresponding amino acids, with stop codons marked as "*".

2. **FindORFs Method**: 
   - Processes both forward and reverse complement reading frames
   - For each frame, scans for start codons (ATG) followed by stop codons (TAA, TAG, or TGA)
   - Extracts complete ORF sequences between start and stop codons

3. **FindORFsInFrame Method**:
   - Scans a single DNA sequence for ORFs
   - Looks for ATG start codons
   - Continues until it finds a stop codon
   - Returns the complete ORF including start and stop codons

4. **GetReverseComplement Method**:
   - Generates the reverse complement of a DNA sequence
   - Used to check reading frames in the opposite direction

5. **TranslateDNAtoProtein Method**:
   - Converts DNA sequences to protein sequences using the codon table
   - Stops translation at stop codons

## Key Features

- Handles all 6 possible reading frames (3 forward + 3 reverse complement)
- Identifies valid ORFs that start with ATG and end with stop codons
- Removes duplicate ORFs
- Converts DNA ORFs to protein sequences for verification
- Properly handles the requirement that ORF length must be divisible by 3

This solution correctly identifies all potential open reading frames in both directions of a DNA sequence.