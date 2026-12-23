```csharp
using System;
using System.Collections.Generic;
using System.Linq;

class Program
{
    static void Main()
    {
        // Read DNA sequence from input
        string dna = Console.ReadLine();
        
        // Count nucleotides
        var counts = CountNucleotides(dna);
        
        // Output results
        Console.WriteLine($"{counts['A']} {counts['C']} {counts['G']} {counts['T']}");
    }
    
    static Dictionary<char, int> CountNucleotides(string dna)
    {
        // Initialize counts for each nucleotide
        var counts = new Dictionary<char, int>
        {
            {'A', 0},
            {'C', 0},
            {'G', 0},
            {'T', 0}
        };
        
        // Iterate through each character in the DNA string
        foreach (char nucleotide in dna)
        {
            if (counts.ContainsKey(nucleotide))
            {
                counts[nucleotide]++;
            }
        }
        
        return counts;
    }
}
```

This C# solution for Rosalind's Counting DNA Nucleotides problem:

1. **Reads** the DNA sequence from standard input
2. **Counts** occurrences of each nucleotide (A, C, G, T) using a Dictionary
3. **Outputs** the counts in the required format: A C G T

The algorithm has:
- **Time Complexity**: O(n) where n is the length of the DNA string
- **Space Complexity**: O(1) since we only store 4 nucleotide counts

Example input: `AGCTTTTCATTCTGACTGCAACGGGCAATATGTCTCTGTGTGGATTAAAAAAAGAGTGTCTGATAGCAGC`
Expected output: `20 12 17 21`