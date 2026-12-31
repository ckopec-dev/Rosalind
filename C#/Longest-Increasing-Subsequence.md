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
        string input = File.ReadAllText("rosalind_lgis.txt");
        string[] lines = input.Trim().Split('\n');
        
        int n = int.Parse(lines[0]);
        int[] permutation = lines[1].Trim().Split(' ').Select(int.Parse).ToArray();
        
        // Find longest increasing subsequence
        List<int> lis = LongestIncreasingSubsequence(permutation);
        
        // Find longest decreasing subsequence
        List<int> lds = LongestDecreasingSubsequence(permutation);
        
        // Output results
        Console.WriteLine(string.Join(" ", lis));
        Console.WriteLine(string.Join(" ", lds));
    }
    
    public static List<int> LongestIncreasingSubsequence(int[] arr)
    {
        if (arr.Length == 0) return new List<int>();
        
        int n = arr.Length;
        int[] parent = new int[n];  // To reconstruct the sequence
        int[] lengths = new int[n]; // Length of LIS ending at each position
        
        // Initialize
        for (int i = 0; i < n; i++)
        {
            parent[i] = -1;
            lengths[i] = 1;
        }
        
        // Fill lengths array using dynamic programming
        for (int i = 1; i < n; i++)
        {
            for (int j = 0; j < i; j++)
            {
                if (arr[i] > arr[j] && lengths[i] < lengths[j] + 1)
                {
                    lengths[i] = lengths[j] + 1;
                    parent[i] = j;
                }
            }
        }
        
        // Find the index with maximum length
        int maxLengthIndex = 0;
        for (int i = 1; i < n; i++)
        {
            if (lengths[i] > lengths[maxLengthIndex])
                maxLengthIndex = i;
        }
        
        // Reconstruct the LIS
        List<int> result = new List<int>();
        int currentIndex = maxLengthIndex;
        while (currentIndex != -1)
        {
            result.Add(arr[currentIndex]);
            currentIndex = parent[currentIndex];
        }
        
        result.Reverse();
        return result;
    }
    
    public static List<int> LongestDecreasingSubsequence(int[] arr)
    {
        if (arr.Length == 0) return new List<int>();
        
        int n = arr.Length;
        int[] parent = new int[n];  // To reconstruct the sequence
        int[] lengths = new int[n]; // Length of LDS ending at each position
        
        // Initialize
        for (int i = 0; i < n; i++)
        {
            parent[i] = -1;
            lengths[i] = 1;
        }
        
        // Fill lengths array using dynamic programming
        for (int i = 1; i < n; i++)
        {
            for (int j = 0; j < i; j++)
            {
                if (arr[i] < arr[j] && lengths[i] < lengths[j] + 1)
                {
                    lengths[i] = lengths[j] + 1;
                    parent[i] = j;
                }
            }
        }
        
        // Find the index with maximum length
        int maxLengthIndex = 0;
        for (int i = 1; i < n; i++)
        {
            if (lengths[i] > lengths[maxLengthIndex])
                maxLengthIndex = i;
        }
        
        // Reconstruct the LDS
        List<int> result = new List<int>();
        int currentIndex = maxLengthIndex;
        while (currentIndex != -1)
        {
            result.Add(arr[currentIndex]);
            currentIndex = parent[currentIndex];
        }
        
        result.Reverse();
        return result;
    }
}
```

This solution implements the Longest Increasing Subsequence (LIS) and Longest Decreasing Subsequence (LDS) algorithms using dynamic programming with backtracking to reconstruct the actual sequences.

**Algorithm Explanation:**

1. **Input Processing**: Read the permutation from input file
2. **Dynamic Programming Approach**: 
   - For each element, calculate the length of the longest increasing/decreasing subsequence ending at that position
   - Use a parent array to keep track of the previous element in the optimal subsequence
3. **Reconstruction**: Backtrack through the parent array to build the actual sequence
4. **Output**: Print both LIS and LDS sequences

**Time Complexity**: O(n²) where n is the length of the permutation
**Space Complexity**: O(n)

The algorithm correctly handles the Rosalind problem requirements by finding both the longest increasing and decreasing subsequences from the given permutation.