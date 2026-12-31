```csharp
using System;
using System.Collections.Generic;
using System.IO;
using System.Linq;

public class Program
{
    public static void Main()
    {
        // Read input from file
        string inputFile = "rosalind_pmch.txt";
        string[] lines = File.ReadAllLines(inputFile);
        
        // Parse the RNA sequence (skip the header line)
        string rnaSequence = string.Join("", lines.Skip(1));
        
        // Calculate perfect matchings
        long result = CalculatePerfectMatchings(rnaSequence);
        
        Console.WriteLine(result);
        
        // Write result to output file
        File.WriteAllText("output.txt", result.ToString());
    }
    
    public static long CalculatePerfectMatchings(string rna)
    {
        // Count nucleotides
        int aCount = 0, uCount = 0, gCount = 0, cCount = 0;
        
        foreach (char nucleotide in rna)
        {
            switch (nucleotide)
            {
                case 'A': aCount++; break;
                case 'U': uCount++; break;
                case 'G': gCount++; break;
                case 'C': cCount++; break;
            }
        }
        
        // For perfect matching, we need equal numbers of complementary pairs
        // A pairs with U, G pairs with C
        long auPairs = Math.Min(aCount, uCount);
        long gcPairs = Math.Min(gCount, cCount);
        
        // Calculate factorial of each pair count
        long result = Factorial(auPairs) * Factorial(gcPairs);
        
        return result;
    }
    
    public static long Factorial(int n)
    {
        if (n <= 1) return 1;
        
        long result = 1;
        for (int i = 2; i <= n; i++)
        {
            result *= i;
        }
        return result;
    }
}
```

This C# solution addresses the Rosalind problem "Perfect Matchings and RNA Secondary Structures" by:

1. **Reading Input**: It reads the RNA sequence from a file, skipping the header line
2. **Nucleotide Counting**: Counts occurrences of each nucleotide (A, U, G, C)
3. **Pair Matching**: Determines the maximum number of valid base pairs:
   - A can pair with U (so we take min(A count, U count))
   - G can pair with C (so we take min(G count, C count))
4. **Permutation Calculation**: Calculates the number of perfect matchings using factorials of the pair counts
5. **Output**: Writes the result to an output file

The key insight is that for a perfect matching in RNA secondary structure:
- Each A must pair with exactly one U (and vice versa)
- Each G must pair with exactly one C (and vice versa)
- The number of ways to arrange these pairs follows the factorial of the number of each type of pair

For example, if there are 3 A's and 3 U's, we can form 3 pairs in 3! = 6 different ways. Similarly for G-C pairs.

The solution handles the mathematical computation efficiently using a simple factorial function and correctly computes the total number of perfect matchings possible.