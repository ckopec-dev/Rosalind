# Rosalind Problem: Complementing a Strand of DNA (C# Solution)

## Problem Description
In DNA strings, symbols 'A' and 'T' are complements of each other, as are 'C' and 'G'. The reverse complement of a DNA string is formed by first taking the reverse of the string, then taking the complement of each symbol.

Given: A DNA string s of length at most 1000 bp.

Return: The reverse complement s^c of s.

## Solution

```csharp
using System;
using System.Collections.Generic;
using System.Linq;

public class Program
{
    public static void Main()
    {
        // Read input DNA string
        string dna = Console.ReadLine();
        
        // Get reverse complement
        string result = GetReverseComplement(dna);
        
        // Output result
        Console.WriteLine(result);
    }
    
    public static string GetReverseComplement(string dna)
    {
        // Dictionary to map nucleotides to their complements
        Dictionary<char, char> complementMap = new Dictionary<char, char>
        {
            {'A', 'T'},
            {'T', 'A'},
            {'C', 'G'},
            {'G', 'C'}
        };
        
        // Convert to character array for easier manipulation
        char[] reversedDna = dna.ToCharArray();
        
        // Reverse the array
        Array.Reverse(reversedDna);
        
        // Complement each nucleotide
        for (int i = 0; i < reversedDna.Length; i++)
        {
            reversedDna[i] = complementMap[reversedDna[i]];
        }
        
        // Convert back to string
        return new string(reversedDna);
    }
}
```

## Alternative Solution (More Concise)

```csharp
using System;
using System.Collections.Generic;
using System.Linq;

public class Program
{
    public static void Main()
    {
        string dna = Console.ReadLine();
        string result = GetReverseComplement(dna);
        Console.WriteLine(result);
    }
    
    public static string GetReverseComplement(string dna)
    {
        Dictionary<char, char> complementMap = new Dictionary<char, char>
        {
            {'A', 'T'},
            {'T', 'A'},
            {'C', 'G'},
            {'G', 'C'}
        };
        
        return new string(dna.Reverse().Select(nucleotide => complementMap[nucleotide]).ToArray());
    }
}
```

## Example

**Input:**
```
AAAACCCGGT
```

**Output:**
```
ACCGGGTTTT
```

## Explanation

1. **Original DNA:** `AAAACCCGGT`
2. **Reversed:** `TGCCCAAAAT`
3. **Complemented:** `ACCGGGTTTT`

The solution works by:
1. Creating a mapping between nucleotides and their complements
2. Reversing the input string
3. Complementing each nucleotide in the reversed string
4. Returning the final result

## Time and Space Complexity

- **Time Complexity:** O(n) where n is the length of the DNA string
- **Space Complexity:** O(n) for storing the result string