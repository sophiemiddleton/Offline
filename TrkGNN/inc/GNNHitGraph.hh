#ifndef TrkGNN_GNNHitGraph_hh
#define TrkGNN_GNNHitGraph_hh
//
// GNN track finding: graph of panel-level ComboHits, ONNX Runtime inference, and grouping of hits into
// track candidates. Must stay identical to the Python training pipeline
// (tracking-studies/exatrkx/gnn: build_graphs.py for features and edges, model.py for the model inputs).
//
#include "Offline/RecoDataProducts/inc/ComboHit.hh"

#include <cstdint>
#include <memory>
#include <string>
#include <vector>

namespace Ort { struct Env; struct Session; struct MemoryInfo; }

namespace mu2e {

  // node features, in the order of build_graphs.NODE_FEATURES / model.FEATURES
  constexpr size_t kGNNNodeFeatures = 17;
  void gnnNodeFeatures(ComboHitCollection const& hits, std::vector<float>& x);

  // candidate edges i -> j (t_i <= t_j): |dplane| <= kmax, |dt| / sqrt(tvar_i + tvar_j) <= maxPull,
  // |dphi| <= phiMax[|dplane|] (Δplane map). Pairs are only formed within tmax (ns).
  struct GNNEdgeConfig {
    int kmax = 14;
    float maxPull = 3.0;
    float tmax = 80.0;
    std::vector<float> phiMax; // indexed by |dplane|
  };
  void gnnBuildEdges(ComboHitCollection const& hits, GNNEdgeConfig const& cfg, std::vector<int64_t>& edgeIndex);
  // edgeIndex layout: [src_0 .. src_{E-1}, dst_0 .. dst_{E-1}] (the ONNX input shape [2, E])

  // ONNX Runtime session for the exported model (inputs x [N, F], edge_index [2, E];
  // outputs edge_score [E], node_prob [N, nclass]). One single-threaded session per module instance.
  class GNNInference {
  public:
    explicit GNNInference(std::string const& onnxFile);
    ~GNNInference();
    void run(std::vector<float>& x, std::vector<int64_t>& edgeIndex,
             std::vector<float>& edgeScore, std::vector<float>& nodeProb, size_t& nclass);
  private:
    std::unique_ptr<Ort::Env> _env;
    std::unique_ptr<Ort::Session> _session;
    std::unique_ptr<Ort::MemoryInfo> _mem;
  };

  // track candidates: hits with nodeProb[class 0] >= minNodeProb, joined by edges with score >= minEdgeScore;
  // connected components with >= minHits hits. Returns hit-index lists.
  std::vector<std::vector<uint16_t>> gnnGroupHits(size_t nhits, std::vector<int64_t> const& edgeIndex,
                                                  std::vector<float> const& edgeScore, std::vector<float> const& nodeProb,
                                                  size_t nclass, float minNodeProb, float minEdgeScore, size_t minHits);
}
#endif
