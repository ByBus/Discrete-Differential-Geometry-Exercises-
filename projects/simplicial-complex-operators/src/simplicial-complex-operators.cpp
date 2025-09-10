// Implement member functions for SimplicialComplexOperators class.
#include "simplicial-complex-operators.h"

#include <unordered_map>

using namespace geometrycentral;
using namespace geometrycentral::surface;

/*
 * Assign a unique index to each vertex, edge, and face of a mesh.
 * All elements are 0-indexed.
 *
 * Input: None. Access geometry via the member variable <geometry>, and pointer to the mesh via <mesh>.
 * Returns: None.
 */
void SimplicialComplexOperators::assignElementIndices() {

    // Needed to access geometry->vertexIndices, etc. as cached quantities.
    // Not needed if you're just using v->getIndex(), etc.
    geometry->requireVertexIndices();
    geometry->requireEdgeIndices();
    geometry->requireFaceIndices();

    // You can set the index field of a vertex via geometry->vertexIndices[v], where v is a Vertex object (or an
    // integer). Similarly you can do edges and faces via geometry->edgeIndices, geometry->faceIndices, like so:
    size_t idx = 0;
    for (Vertex v : mesh->vertices()) {
        idx = geometry->vertexIndices[v];
    }

    for (Edge e : mesh->edges()) {
        idx = geometry->edgeIndices[e];
    }

    for (Face f : mesh->faces()) {
        idx = geometry->faceIndices[f];
    }

    // You can more easily get the indices of mesh elements using the function getIndex(), albeit less efficiently and
    // technically less safe (although you don't need to worry about it), like so:
    //
    //      v.getIndex()
    //
    // where v can be a Vertex, Edge, Face, Halfedge, etc. For example:

    for (Vertex v : mesh->vertices()) {
        idx = v.getIndex(); // == geometry->vertexIndices[v])
    }

    // Geometry Central already sets the indices for us, though, so this function is just here for demonstration.
    // You don't have to do anything :)
}

/*
 * Construct the unsigned vertex-edge adjacency matrix A0.
 *
 * Input:
 * Returns: The sparse vertex-edge adjacency matrix which gets stored in the global variable A0.
 */
SparseMatrix<size_t> SimplicialComplexOperators::buildVertexEdgeAdjacencyMatrix() const {
    size_t rows = mesh->nEdges();
    size_t cols = mesh->nVertices();
    SparseMatrix<size_t> matrix = SparseMatrix<size_t>(rows, cols);
    matrix.reserve(Eigen::VectorXi::Constant(cols, 2));
    // Note: You can build an Eigen sparse matrix from triplets, then return it as a Geometry Central SparseMatrix.
    // See <https://eigen.tuxfamily.org/dox/group__TutorialSparse.html> for documentation.
    EdgeSet edges = mesh->edges();
    for (Edge edge : edges) {
        size_t edgeIndex = edge.getIndex();
        std::array<Vertex, 2> vertices = edge.adjacentVertices();
        for (Vertex v : vertices) {
            matrix.insert(edgeIndex, v.getIndex()) = 1;
        }
    }

    return matrix;
}

/*
 * Construct the unsigned face-edge adjacency matrix A1.
 *
 * Input:
 * Returns: The sparse face-edge adjacency matrix which gets stored in the global variable A1.
 */
SparseMatrix<size_t> SimplicialComplexOperators::buildFaceEdgeAdjacencyMatrix() const {
    size_t rows = mesh->nFaces();
    size_t cols = mesh->nEdges();
    SparseMatrix<size_t> matrix = SparseMatrix<size_t>(rows, cols);
    matrix.reserve(Eigen::VectorXi::Constant(cols, 2));

    for (Face face : mesh->faces()) {
        auto faceIndex = face.getIndex();
        for (Edge edge : face.adjacentEdges()) {
            matrix.insert(faceIndex, edge.getIndex()) = 1;
        }
    }
    matrix.makeCompressed();
    return matrix;
}

/*
 * Construct a vector encoding the vertices in the selected subset of simplices.
 *
 * Input: Selected subset of simplices.
 * Returns: Vector of length |V|, where |V| = # of vertices in the mesh.
 */
Vector<size_t> SimplicialComplexOperators::buildVertexVector(const MeshSubset& subset) const {
    auto vector = Vector<size_t>(mesh->nVertices());
    vector.setZero();

    for (const size_t v : subset.vertices) {
        vector[v] = 1;
    }

    return vector;
}

/*
 * Construct a vector encoding the edges in the selected subset of simplices.
 *
 * Input: Selected subset of simplices.
 * Returns: Vector of length |E|, where |E| = # of edges in mesh.
 */
Vector<size_t> SimplicialComplexOperators::buildEdgeVector(const MeshSubset& subset) const {
    auto vector = Vector<size_t>(mesh->nEdges());
    vector.setZero();

    for (const size_t edge : subset.edges) {
        vector[edge] = 1;
    }

    return vector;
}

/*
 * Construct a vector encoding the faces in the selected subset of simplices.
 *
 * Input: Selected subset of simplices.
 * Returns: Vector of length |F|, where |F| = # of faces in mesh.
 */
Vector<size_t> SimplicialComplexOperators::buildFaceVector(const MeshSubset& subset) const {
    auto vector = Vector<size_t>(mesh->nFaces());
    vector.setZero();

    for (const size_t face : subset.faces) {
        vector[face] = 1;
    }

    return vector;
}

/*
 * Compute the simplicial star St(S) of the selected subset of simplices.
 *
 * Input: A MeshSubset object containing the indices of the currently active vertices, edges, and faces, respectively.
 * Returns: The star of the given subset.
 */
MeshSubset SimplicialComplexOperators::star(const MeshSubset& subset) const {
    auto vertVector = buildVertexVector(subset);
    auto edgesVector = buildEdgeVector(subset);

    auto vertsToEdge = buildVertexEdgeAdjacencyMatrix();
    auto faceToEdge = buildFaceEdgeAdjacencyMatrix();

    std::set<size_t> edgesStar(subset.edges.begin(), subset.edges.end());
    std::set<size_t> facesStar(subset.faces.begin(), subset.faces.end());

    for (int k = 0; k < vertsToEdge.outerSize(); ++k) {
        for (SparseMatrix<size_t>::InnerIterator it(vertsToEdge, k); it; ++it) {
            if (vertVector(it.col()) == 1) {
                auto edge = it.row();
                edgesStar.insert(edge);
                edgesVector[edge] = 1;
            }
        }
    }

    for (int k = 0; k < faceToEdge.outerSize(); ++k) {
        for (SparseMatrix<size_t>::InnerIterator it(faceToEdge, k); it; ++it) {
            if (edgesVector(it.col()) == 1) {
                facesStar.insert(it.row());
            }
        }
    }

    return MeshSubset(subset.vertices, edgesStar, facesStar);
}


/*
 * Compute the closure Cl(S) of the selected subset of simplices.
 *
 * Input: A MeshSubset object containing the indices of the currently active vertices, edges, and faces, respectively.
 * Returns: The closure of the given subset.
 */
MeshSubset SimplicialComplexOperators::closure(const MeshSubset& subset) const {
    std::set<size_t> verticesClosure(subset.vertices.begin(), subset.vertices.end());
    std::set<size_t> edgesClosure(subset.edges.begin(), subset.edges.end());

    auto edgesVector = buildEdgeVector(subset);
    auto facesVector = buildFaceVector(subset);

    auto faceToEdge = buildFaceEdgeAdjacencyMatrix();
    auto vertsToEdge = buildVertexEdgeAdjacencyMatrix();

    for (int k = 0; k < faceToEdge.outerSize(); ++k) {
        for (SparseMatrix<size_t>::InnerIterator it(faceToEdge, k); it; ++it) {
            Eigen::Index face = it.row();
            if (facesVector(face) == 1) {
                Eigen::Index edge = it.col();
                edgesClosure.insert(edge);
                edgesVector[edge] = 1;
            }
        }
    }

    for (int k = 0; k < vertsToEdge.outerSize(); ++k) {
        for (SparseMatrix<size_t>::InnerIterator it(vertsToEdge, k); it; ++it) {
            if (edgesVector(it.row()) == 1) {
                auto vert = it.col();
                verticesClosure.insert(vert);
            }
        }
    }


    return MeshSubset(verticesClosure, edgesClosure, subset.faces);
}

/*
 * Compute the link Lk(S) of the selected subset of simplices.
 *
 * Input: A MeshSubset object containing the indices of the currently active vertices, edges, and faces, respectively.
 * Returns: The link of the given subset.
 */
MeshSubset SimplicialComplexOperators::link(const MeshSubset& subset) const {
    auto sc = closure(star(subset));
    auto cs = star(closure(subset));

    sc.deleteSubset(cs);

    return sc;
}

/*
 * Return true if the selected subset is a simplicial complex, false otherwise.
 *
 * Input: A MeshSubset object containing the indices of the currently active vertices, edges, and faces, respectively.
 * Returns: True if given subset is a simplicial complex, false otherwise.
 */
bool SimplicialComplexOperators::isComplex(const MeshSubset& subset) const {
    return subset.equals(closure(subset));
}

/*
 * Check if the given subset S is a pure simplicial complex. If so, return the degree of the complex. Otherwise, return
 * -1.
 *
 * Input: A MeshSubset object containing the indices of the currently active vertices, edges, and faces, respectively.
 * Returns: int representing the degree of the given complex (-1 if not pure)
 */
int SimplicialComplexOperators::isPureComplex(const MeshSubset& subset) const {
    std::set<size_t> verts, edges, faces;
    int degree = -1;
    if (!subset.faces.empty()) {
        degree = 2;
        faces.insert(subset.faces.begin(), subset.faces.end());
    } else if (!subset.edges.empty()) {
        degree = 1;
        edges.insert(subset.edges.begin(), subset.edges.end());
    } else if (!subset.vertices.empty()) {
        return 0;
    }

    if (degree > 0 && subset.equals(closure(MeshSubset(verts, edges, faces)))) return degree;
    return -1;
}

/*
 * Compute the set of simplices contained in the boundary bd(S) of the selected subset S of simplices.
 *
 * Input: A MeshSubset object containing the indices of the currently active vertices, edges, and faces, respectively.
 * Returns: The boundary of the given subset.
 */
MeshSubset SimplicialComplexOperators::boundary(const MeshSubset& subset) const {
    auto boundary = MeshSubset();

    if (!subset.faces.empty()) {
        std::set<size_t> edges;
        std::unordered_map<size_t, int> edgesCount;

        for (size_t faceIndex : subset.faces) {
            auto edgesOfFace = (mesh->face(faceIndex)).adjacentEdges();
            for (Edge edge : edgesOfFace) {
                size_t edgeIndex = edge.getIndex();
                int count = ++edgesCount[edgeIndex];
                if (count == 1) {
                    edges.insert(edgeIndex);
                } else if (count == 2) {
                    edges.erase(edgeIndex);
                }
            }
        }
        boundary.addEdges(edges);
        boundary = closure(boundary);
    }

    if (!subset.edges.empty()) {
        std::set<size_t> vertices;
        std::unordered_map<size_t, int> vertsCount;

        for (size_t edgeIndex : subset.edges) {
            auto vertsOfEdge = (mesh->edge(edgeIndex)).adjacentVertices();
            for (Vertex vert : vertsOfEdge) {
                size_t vertIndex = vert.getIndex();
                int count = ++vertsCount[vertIndex];
                if (count == 1) {
                    vertices.insert(vertIndex);
                } else if (count == 2) {
                    vertices.erase(vertIndex);
                }
            }
        }
        boundary.addVertices(vertices);
    }

    return boundary;
}