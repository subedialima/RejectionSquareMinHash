// Implementation of the two query methods: LSH and brute force

#include "query.h"
#include "util.h"
#include <mpi.h>
#include <vector>
#include <utility>

 
  void queryThreadFunct(
    unordered_map<string, GEOSGeometry*> centeredQueryGeosWithID,
    unordered_map<string, pair<GEOSGeometry*, vector<double>>> geometrySketchMap,
    vector<HashMap<std::string>*> hashMaps,
    int numNeighbors,
    int hashLength,
    vector<vector<unsigned int>>& seeds,
    int rank,
    ResultType& LSHoutput,
    BoundingBox& bbox,
    vector<vector<GEOSGeometry*>>& global_MBR_grid)
{
    // ================= GEOS Context =================
    GEOSContextHandle_t ctx = GEOS_init_r();
    GEOSContext_setNoticeHandler_r(ctx, geosMessageHandler);
    GEOSContext_setErrorHandler_r(ctx, geosErrorHandler);

    double hashingStart, hashingEnd, hashingTotal = 0.0;
    double queryingStart, queryingEnd, queryingTotal = 0.0;

    // ================= Pruning Counters (LOCAL) =================
    long long totalLSHRefinements = 0;
    long long totalPossible = 0;

    unordered_map<string, pair<GEOSGeometry*, vector<double>>> QuerygeometrySketchMap;

    // ================= Sketch Generation =================
    for (const auto& pair : centeredQueryGeosWithID) {
        const string& id = pair.first;
        GEOSGeometry* geometry = pair.second;

        vector<double> sketchResult = sketch(ctx, &global_MBR_grid, geometry);
        if (!sketchResult.empty()) {
            QuerygeometrySketchMap[id] = make_pair(geometry, sketchResult);
        }
    }

    int gridSizeX = global_MBR_grid.size();
    int gridSizeY = global_MBR_grid[0].size();

    // ================= Query Loop =================
    for (const auto& item : QuerygeometrySketchMap) {

        const string& queryID = item.first;
        GEOSGeometry* queryGeo = item.second.first;
        const vector<double>& sketch = item.second.second;

        if (!queryGeo || GEOSGeomTypeId_r(ctx, queryGeo) != GEOS_POLYGON)
            continue;

        const GEOSGeometry* exteriorRing = GEOSGetExteriorRing_r(ctx, queryGeo);
        const GEOSCoordSequence* seq = GEOSGeom_getCoordSeq_r(ctx, exteriorRing);

        unsigned int numPoints;
        GEOSCoordSeq_getSize_r(ctx, seq, &numPoints);
        if (numPoints < 3) continue;

        vector<Point> queryPolygon;
        for (unsigned int i = 0; i < numPoints; ++i) {
            double x, y;
            GEOSCoordSeq_getX_r(ctx, seq, i, &x);
            GEOSCoordSeq_getY_r(ctx, seq, i, &y);
            queryPolygon.push_back({x, y});
        }

        unordered_set<int> occupiedCells =
            precomputeOccupiedCells(sketch, gridSizeX, gridSizeY);

        vector<pair<double, string>> nn;
        unordered_set<string> visitedForQuery;

        int refinementCount = 0;
        int possible = 0;

        // ================= Hash Table Loop =================
        for (unsigned int h = 0; h < hashMaps.size(); h++) {

            hashingStart = MPI_Wtime();
            vector<int> hash = hash2d(queryPolygon, hashLength, bbox, seeds[h], ctx);
            hashingEnd = MPI_Wtime();
            hashingTotal += hashingEnd - hashingStart;

            queryingStart = MPI_Wtime();

            const list<string>* bucket = hashMaps[h]->get(hash);
            if (bucket != nullptr) {

                possible += bucket->size();   // BEFORE pruning

                for (const string& neighborID : *bucket) {
                    if (visitedForQuery.insert(neighborID).second) {

                        auto it = geometrySketchMap.find(neighborID);
                        if (it != geometrySketchMap.end()) {
                            double dist = jaccardDistance(ctx, queryGeo, it->second.first);
                            refinementCount++;               // ACTUAL refinements
                            nn.emplace_back(dist, neighborID);
                        }
                    }
                }
            }

            queryingEnd = MPI_Wtime();
            queryingTotal += queryingEnd - queryingStart;
        }

        totalLSHRefinements += refinementCount;
        totalPossible += possible;

        sort(nn.begin(), nn.end(),
             [](const auto& a, const auto& b) { return a.first < b.first; });

        if ((int)nn.size() > numNeighbors)
            nn.resize(numNeighbors);

        LSHoutput.push_back(make_pair(queryID, nn));
    }

    // ================= MPI REDUCTION =================
    long long globalLSHRefinements = 0;
    long long globalPossible = 0;
    double maxhashingTotal = 0.0;
    double maxqueryingTotal = 0.0;

    MPI_Reduce(&hashingTotal, &maxhashingTotal, 1, MPI_DOUBLE, MPI_MAX, 0, MPI_COMM_WORLD);
    MPI_Reduce(&queryingTotal, &maxqueryingTotal, 1, MPI_DOUBLE, MPI_MAX, 0, MPI_COMM_WORLD);
    MPI_Reduce(&totalLSHRefinements, &globalLSHRefinements,
               1, MPI_LONG_LONG, MPI_SUM, 0, MPI_COMM_WORLD);
    MPI_Reduce(&totalPossible, &globalPossible,
               1, MPI_LONG_LONG, MPI_SUM, 0, MPI_COMM_WORLD);

    if (rank == 0) {
        std::cout << "Max LSH Hashing Time: " << maxhashingTotal << " seconds\n";
        std::cout << "Max Querying Time (LSH + refinement): "
                  << maxqueryingTotal << " seconds\n";

        std::cout << "\n=== Global LSH Pruning Stats ===\n";
        std::cout << "Total refined candidates: " << globalLSHRefinements << "\n";
        std::cout << "Total possible candidates: " << globalPossible << "\n";

        if (globalPossible > 0) {
            std::cout << "Overall pruning ratio: "
                      << (1.0 - (double)globalLSHRefinements / globalPossible) * 100.0
                      << "%\n";
        }
    }

    GEOS_finish_r(ctx);
}

//copy geometries + id's
vector<GEOSGeometry *> *copyGeometriesFromMap(const unordered_map<string, GEOSGeometry *> *original, GEOSContextHandle_t ctx) 
{
    vector<GEOSGeometry *> *copy = new vector<GEOSGeometry *>();
    for (const auto &pair : *original) {
        // Make a copy of the geometry
        GEOSGeometry *copyGeometry = GEOSGeom_clone_r(ctx, pair.second);
        copy->push_back(copyGeometry);
    }
    return copy;
}



// Function to print the contents of each HashMap in the vector
void printAllHashMaps(const std::vector<HashMap<std::string>*>& maps) {
    for (size_t i = 0; i < maps.size(); ++i) {
        std::cout << "Hash Map " << i << ":" << std::endl;
        // Call the print method on the current HashMap instance
        maps[i]->print(true); 
    }
}

//generate lsh hashes of geos geometries for further querying
void LSHHashFunction(
    const unordered_map<string, GEOSGeometry*>& geos, // Changed to unordered_map
    int rank,
    const unordered_map<string, GEOSGeometry*> centeredQueryGeosWithID,
    unsigned int numNeighbor,
    int gridSize,
    int hashLength ,
   // std::vector<std::pair<std::pair<std::string, GEOSGeom_t*>, std::vector<std::pair<double, std::pair<std::string, GEOSGeom_t*>>>>>& LSHoutput,
    ResultType& LSHoutput,
    GEOSContextHandle_t ctx) 
{

 // Create a new GEOS context handler
   
    GEOSContext_setNoticeHandler_r(ctx, geosMessageHandler);
    GEOSContext_setErrorHandler_r(ctx, geosErrorHandler);
    GEOSWKTWriter* wktWriter = GEOSWKTWriter_create_r(ctx);
    
    //copy original geometries as when original geometries was used, it was resulting in segmentation fault
    unordered_map<string, GEOSGeometry*> geosCopy = copyGeometriesMap(geos, ctx);
  

   // Vector to hold centered geometries
    unordered_map<string, GEOSGeometry*> centeredGeosWithID
   

//not centering 
for (const auto& pair : geos) {
    const GEOSGeometry* geom = pair.second;
    if (!geom) continue;

    int geomType = GEOSGeomTypeId_r(ctx, geom);
    if (geomType != GEOS_POLYGON && geomType != GEOS_MULTIPOLYGON) continue;

    const GEOSGeometry* useGeom = geom;
    if (geomType == GEOS_MULTIPOLYGON)
        useGeom = GEOSGetGeometryN_r(ctx, geom, 0);

    if (useGeom)
        centeredGeosWithID[pair.first] = GEOSGeom_clone_r(ctx, useGeom);
}

 vector<GEOSGeometry*> geometries;
 
 //for centering
// for (const auto& pair : geosCopy) {
//     GEOSGeometry* originalGeometry = pair.second;
//     // Call the centerGeometry function on the original geometry
//     GEOSGeometry* centeredGeometry = centerGeometry(ctx, originalGeometry);
//     if (centeredGeometry != nullptr) {
//         // Successfully centered the geometry, add it to the vector
//         geometries.push_back(centeredGeometry);
//          GEOSGeom_destroy_r(ctx, originalGeometry);
//     } else {
//         // Centering failed, handle the error accordingly
//         cerr << "Warning: Failed to center geometry for ID " << pair.first << endl;
//     }
// }

// //not centering
for (const auto& pair : geosCopy) {

    const GEOSGeometry* geom = pair.second;
    if (!geom) continue;

    int geomType = GEOSGeomTypeId_r(ctx, geom);
    if (geomType != GEOS_POLYGON && geomType != GEOS_MULTIPOLYGON)
        continue;

    const GEOSGeometry* useGeom = geom;
    if (geomType == GEOS_MULTIPOLYGON)
        useGeom = GEOSGetGeometryN_r(ctx, geom, 0);

    if (useGeom) {
        GEOSGeometry* cloned =
            GEOSGeom_clone_r(ctx, useGeom);

        if (cloned)
            geometries.push_back(cloned);
    }
}



double hashingStart, hashingEnd, hashingTotal = 0.0;
double insertStart, insertEnd, insertTotal = 0.0;

// Start timing LSH
    double startTimeLSH = MPI_Wtime();
    
// Start construction timing  for polygon MBR, grids, sketch 
  double startTimeConstruction = MPI_Wtime();

// Start construction timing  for polygon MBR, grids, sketch 
 double startTimeMBR = MPI_Wtime();
  //Create Global MBR parallely by calling GlobalMbr_parallel function
  GEOSGeometry *global_MBR = GlobalMbr_parallel(&geometries, rank);
  
  //Creating grid over MBR in root only
  vector<vector<GEOSGeometry *>> global_MBR_grid = createGrid(ctx,
                                            global_MBR, gridSize); 
                                            
unordered_map<string, pair<GEOSGeometry*, vector<double>>> geometrySketchMap;
                                            
 // Create sketch for each geometry in the unordered_map centeredQueryGeosWithID
   for (const auto& pair : centeredGeosWithID) 
  {
    const string& id = pair.first; // Unique ID of the geometry
    GEOSGeometry* geometry = pair.second; // Geometry pointer

    vector<double> sketchResult = sketch(ctx, &global_MBR_grid, geometry);
    if (sketchResult.empty()) 
    {
        cerr << "Warning: Sketch generated for geometry with ID " << id << " is empty." << endl;
    } else 
    {
        geometrySketchMap[id] = make_pair(geometry, sketchResult);
    }
  }


// OVERALL time for construction 
    double endTimeMBR = MPI_Wtime();
    double totalTimeMBR = endTimeMBR - startTimeMBR;
    
double maxTotalTimeMBR;

// Use MPI_Reduce to find the maximum hashing time across all processes
MPI_Reduce(&totalTimeMBR, &maxTotalTimeMBR, 1, MPI_DOUBLE, MPI_MAX, 0, MPI_COMM_WORLD);


// The master process (rank 0) prints the maximum hashing time
if (rank == 0)
 {
    std::cout << "time for construction of globalMBR for input: " << totalTimeMBR << " seconds" << std::endl;
}

//vector<unsigned int> seeds = {100 ,360, 550, 880, 900}; // Example seeds
//std::vector<unsigned int> baseSeeds = {100, 360, 550, 880};  // Base seed list

int nmaps =8;

std::vector<HashMap<string>*> maps(nmaps);
for (size_t i = 0; i < nmaps; ++i)
 {
maps[i] = new HashMap<string>(500, 5, nullptr); 
 } // Adjust the template parameter to int

// 🔹 Generate different seeds per hash table
    
        vector<unsigned int> baseSeeds = {100, 360, 550, 880, 400};
       
        vector<vector<unsigned int>> tableSeeds(nmaps, vector<unsigned int>(hashLength));


    // Get the envelope of the global MBR
 GEOSGeometry* mbrEnvelope = GEOSEnvelope_r(ctx, global_MBR);
if (!mbrEnvelope) {
    cerr << "Error: Failed to compute envelope for the global MBR." << endl;
    return;
}


 BoundingBox globalBoundingBox = extractBoundingBox(ctx, mbrEnvelope);
  
    
  for (const auto& pair : geometrySketchMap) {
    const string& id = pair.first;
    GEOSGeometry* centeredGeometry = pair.second.first; // Get centered geometry
    const vector<double>& sketch = pair.second.second;  // Get associated sketch vector
    
    // Define Grid Size
    int gridSizeX = global_MBR_grid.size();
    int gridSizeY = global_MBR_grid[0].size();
    
    // Precompute occupied grid cells
    unordered_set<int> occupiedCells = precomputeOccupiedCells(sketch, gridSizeX, gridSizeY);


    // Validate before calling hash2d
    if (!centeredGeometry) {
        cerr << "Skipping ID " << id << " - Geometry is NULL." << endl;
        continue;
    }
    
    if (GEOSGeomTypeId_r(ctx, centeredGeometry) != GEOS_POLYGON) {
        cerr << "Skipping ID " << id << " - Not a valid Polygon." << endl;
        continue;
    }

    // Extract exterior ring
    const GEOSGeometry* exteriorRing = GEOSGetExteriorRing_r(ctx, centeredGeometry);
    if (!exteriorRing) {
        cerr << "Error: Failed to retrieve exterior ring for polygon ID " << id << endl;
        continue;
    }
    
    // Retrieve coordinate sequence
    const GEOSCoordSequence* seq = GEOSGeom_getCoordSeq_r(ctx, exteriorRing);
    if (!seq) {
        cerr << "Error: Failed to retrieve coordinate sequence for polygon ID " << id << endl;
        continue;
    }

    // Get number of points
    unsigned int numPoints;
    GEOSCoordSeq_getSize_r(ctx, seq, &numPoints);
    
    if (numPoints < 3) {
        cerr << "Error: Polygon ID " << id << " has less than 3 points!" << endl;
        continue;
    }

    // Convert to vector of points
    vector<Point> polygon;
    for (size_t i = 0; i < numPoints; ++i) {
        double x, y;
        GEOSCoordSeq_getX_r(ctx, seq, i, &x);
        GEOSCoordSeq_getY_r(ctx, seq, i, &y);
        polygon.push_back({x, y});
    }

    try {
        hashingStart = MPI_Wtime();
 
        for (size_t h = 0; h < nmaps; ++h) {
        
            for (size_t i = 0; i < hashLength; ++i) {
        tableSeeds[h][i] = baseSeeds[i % baseSeeds.size()] + h * 123 + i * 17;  // Different per table & per seed
    }
    
    
   vector<int> hash = hash2d(polygon, hashLength, globalBoundingBox, tableSeeds[h], ctx);


            maps[h]->insert(hash, id);

        }

        hashingEnd = MPI_Wtime();
        hashingTotal += hashingEnd - hashingStart;


    } 
    catch (const std::exception& e) {
        std::cerr << "Error hashing sketch for ID " << id << ": " << e.what() << std::endl;
    }
}

//printAllHashMaps(maps);   

  //for hshing and hashmap insertion 
double maxhashingTotal;
double maxinsertTotal;

// Use MPI_Reduce to find the maximum hashing time across all processes
MPI_Reduce(&hashingTotal, &maxhashingTotal, 1, MPI_DOUBLE, MPI_MAX, 0, MPI_COMM_WORLD);
MPI_Reduce(&insertTotal, &maxinsertTotal, 1, MPI_DOUBLE, MPI_MAX, 0, MPI_COMM_WORLD);

if (rank == 0)
{
std::cout << "LSH Hashing Time: " << maxhashingTotal << " seconds" << std::endl;
std::cout << "hash map insertion Time: " << maxinsertTotal << " seconds" << std::endl;
}
 
//queryThreadFunct(centeredQueryGeosWithID,geometrySketchMap, maps, numNeighbor, hashLength, baseSeeds, rank, LSHoutput, globalBoundingBox, global_MBR_grid);
queryThreadFunct(centeredQueryGeosWithID, geometrySketchMap, maps, numNeighbor, hashLength, tableSeeds, rank, LSHoutput, globalBoundingBox, global_MBR_grid);

  if (LSHoutput.empty()) {
        std::cout << "LSHoutput is empty." << std::endl;
    }


    // Cleanup
    for (auto& pair : centeredGeosWithID) {
        GEOSGeom_destroy_r(ctx, pair.second);
    }
    //}
    GEOSGeom_destroy_r(ctx, global_MBR); 
}
