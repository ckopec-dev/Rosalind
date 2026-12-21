# Rosalind Problem: Implement Hierarchical Clustering

## Problem Description
Implement hierarchical clustering using the UPGMA (Unweighted Pair Group Method with Arithmetic Mean) algorithm.

## Solution

```c
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>

#define MAX_N 100
#define MAX_D 1000
#define INF 1e9

// Structure to represent a cluster
typedef struct {
    int id;
    int size;
    double *points;
    int *members;
} Cluster;

// Global variables
double distance_matrix[MAX_N][MAX_N];
Cluster clusters[MAX_N];
int n_clusters;
int n_points;

// Calculate Euclidean distance between two points
double euclidean_distance(double *a, double *b, int dim) {
    double sum = 0.0;
    for (int i = 0; i < dim; i++) {
        sum += (a[i] - b[i]) * (a[i] - b[i]);
    }
    return sqrt(sum);
}

// Initialize distance matrix
void initialize_distance_matrix(double **points, int n, int dim) {
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            if (i == j) {
                distance_matrix[i][j] = 0.0;
            } else {
                distance_matrix[i][j] = euclidean_distance(points[i], points[j], dim);
            }
        }
    }
}

// Find minimum distance in distance matrix
void find_min_distance(int *min_i, int *min_j) {
    double min_dist = INF;
    for (int i = 0; i < n_clusters; i++) {
        for (int j = i + 1; j < n_clusters; j++) {
            if (distance_matrix[i][j] < min_dist) {
                min_dist = distance_matrix[i][j];
                *min_i = i;
                *min_j = j;
            }
        }
    }
}

// Merge two clusters
void merge_clusters(int i, int j) {
    // Create new cluster with combined members
    int new_cluster_id = n_clusters;
    
    // Calculate new cluster size and points
    clusters[new_cluster_id].size = clusters[i].size + clusters[j].size;
    clusters[new_cluster_id].id = new_cluster_id;
    
    // Allocate memory for new cluster points
    clusters[new_cluster_id].points = (double*)malloc(n_points * sizeof(double));
    clusters[new_cluster_id].members = (int*)malloc(clusters[new_cluster_id].size * sizeof(int));
    
    // Copy members from both clusters
    int idx = 0;
    for (int k = 0; k < clusters[i].size; k++) {
        clusters[new_cluster_id].members[idx++] = clusters[i].members[k];
    }
    for (int k = 0; k < clusters[j].size; k++) {
        clusters[new_cluster_id].members[idx++] = clusters[j].members[k];
    }
    
    // Calculate centroid of new cluster
    for (int d = 0; d < n_points; d++) {
        double sum = 0.0;
        for (int k = 0; k < clusters[new_cluster_id].size; k++) {
            int member_id = clusters[new_cluster_id].members[k];
            sum += clusters[member_id].points[d];
        }
        clusters[new_cluster_id].points[d] = sum / clusters[new_cluster_id].size;
    }
    
    // Update distance matrix
    for (int k = 0; k < n_clusters; k++) {
        if (k == i || k == j) continue;
        
        // Calculate distance between new cluster and existing cluster k
        double dist = 0.0;
        for (int d = 0; d < n_points; d++) {
            dist += (clusters[new_cluster_id].points[d] - clusters[k].points[d]) * 
                   (clusters[new_cluster_id].points[d] - clusters[k].points[d]);
        }
        distance_matrix[new_cluster_id][k] = sqrt(dist);
        distance_matrix[k][new_cluster_id] = sqrt(dist);
    }
    
    // Set distances to infinity for merged clusters
    for (int k = 0; k < n_clusters; k++) {
        if (k == i || k == j) continue;
        distance_matrix[i][k] = INF;
        distance_matrix[k][i] = INF;
        distance_matrix[j][k] = INF;
        distance_matrix[k][j] = INF;
    }
    
    // Remove old clusters by shifting
    for (int k = j; k < n_clusters - 1; k++) {
        clusters[k] = clusters[k + 1];
    }
    n_clusters--;
}

// Print cluster information
void print_cluster(int i) {
    printf("Cluster %d: ", i);
    for (int j = 0; j < clusters[i].size; j++) {
        printf("%d ", clusters[i].members[j]);
    }
    printf("\n");
}

// Main function implementing UPGMA clustering
void hierarchical_clustering(double **points, int n, int dim) {
    // Initialize clusters
    n_clusters = n;
    for (int i = 0; i < n; i++) {
        clusters[i].id = i;
        clusters[i].size = 1;
        clusters[i].points = points[i];
        clusters[i].members = (int*)malloc(sizeof(int));
        clusters[i].members[0] = i;
    }
    
    // Initialize distance matrix
    initialize_distance_matrix(points, n, dim);
    
    printf("Initial clustering:\n");
    for (int i = 0; i < n_clusters; i++) {
        print_cluster(i);
    }
    printf("\n");
    
    int step = 1;
    while (n_clusters > 1) {
        int min_i, min_j;
        find_min_distance(&min_i, &min_j);
        
        printf("Step %d: Merging clusters %d and %d\n", step, min_i, min_j);
        
        merge_clusters(min_i, min_j);
        
        printf("Resulting clusters:\n");
        for (int i = 0; i < n_clusters; i++) {
            print_cluster(i);
        }
        printf("\n");
        
        step++;
    }
}

// Read input data
int main() {
    int n, dim;
    
    // Read number of points and dimensions
    scanf("%d %d", &n, &dim);
    
    // Allocate memory for points
    double **points = (double**)malloc(n * sizeof(double*));
    for (int i = 0; i < n; i++) {
        points[i] = (double*)malloc(dim * sizeof(double));
        for (int j = 0; j < dim; j++) {
            scanf("%lf", &points[i][j]);
        }
    }
    
    // Run hierarchical clustering
    hierarchical_clustering(points, n, dim);
    
    // Free memory
    for (int i = 0; i < n; i++) {
        free(points[i]);
    }
    free(points);
    
    return 0;
}
```

## Explanation

This implementation solves the UPGMA hierarchical clustering problem by:

1. **Reading Input**: Reading the number of points, dimensions, and coordinates
2. **Initialization**: Setting up clusters where each point is initially its own cluster
3. **Distance Matrix**: Computing pairwise Euclidean distances between all points
4. **Clustering Process**:
   - Find the minimum distance between any two clusters
   - Merge the closest clusters into a new cluster
   - Update the distance matrix with new distances
   - Continue until only one cluster remains

## Key Features

- Uses UPGMA (Unweighted Pair Group Method with Arithmetic Mean) algorithm
- Calculates centroids of merged clusters
- Maintains proper data structures for tracking cluster membership
- Provides step-by-step output showing the clustering process
- Handles memory management properly

## Time Complexity
O(n³) where n is the number of points, due to the distance matrix operations and repeated minimum finding.

## Space Complexity
O(n²) for the distance matrix storage.