#include "Offline/TrkGNN/inc/GNNHitGraph.hh"

#include "onnxruntime/onnxruntime_cxx_api.h"

#include <algorithm>
#include <cmath>
#include <numeric>

namespace mu2e {

  void gnnNodeFeatures(ComboHitCollection const& hits, std::vector<float>& x) {
    x.resize(hits.size() * kGNNNodeFeatures);
    for (size_t i = 0; i < hits.size(); ++i) {
      auto const& ch = hits[i];
      float* f = &x[i * kGNNNodeFeatures];
      f[0] = ch.pos().x(); f[1] = ch.pos().y(); f[2] = ch.pos().z();
      f[3] = ch.correctedTime(); f[4] = ch.timeVar();
      f[5] = ch.uDir2D().x(); f[6] = ch.uDir2D().y();
      f[7] = ch.uVar(); f[8] = ch.vVar(); f[9] = ch.wVar();
      f[10] = ch.wireDist(); f[11] = ch.energyDep(); f[12] = ch.nStrawHits();
      f[13] = ch.strawId().plane(); f[14] = ch.strawId().panel();
      f[15] = ch.driftTime(); f[16] = ch.propTime();
    }
  }

  void gnnBuildEdges(ComboHitCollection const& hits, GNNEdgeConfig const& cfg, std::vector<int64_t>& edgeIndex) {
    const size_t n = hits.size();
    std::vector<size_t> o(n);
    std::iota(o.begin(), o.end(), 0);
    std::stable_sort(o.begin(), o.end(), [&](size_t a, size_t b) { return hits[a].correctedTime() < hits[b].correctedTime(); });
    std::vector<float> phi(n);
    for (size_t i = 0; i < n; ++i) phi[i] = std::atan2(hits[i].pos().y(), hits[i].pos().x());
    std::vector<int64_t> src, dst;
    // same pair order as build_graphs.build_edges: offset k in time order, then position
    for (size_t k = 1; k < n; ++k) {
      bool any = false;
      for (size_t m = 0; m + k < n; ++m) {
        const size_t a = o[m], b = o[m + k];
        const float dt = hits[b].correctedTime() - hits[a].correctedTime();
        if (dt > cfg.tmax) continue;
        any = true;
        const int dp = std::abs(int(hits[a].strawId().plane()) - int(hits[b].strawId().plane()));
        if (dp > cfg.kmax) continue;
        if (std::fabs(dt) / std::sqrt(hits[a].timeVar() + hits[b].timeVar()) > cfg.maxPull) continue;
        float d = std::fabs(phi[a] - phi[b]);
        d = std::min(d, float(2 * M_PI) - d);
        const size_t ik = std::min<size_t>(dp, cfg.phiMax.size() - 1);
        if (d > cfg.phiMax[ik]) continue;
        src.push_back(a); dst.push_back(b);
      }
      if (!any) break;
    }
    edgeIndex.clear();
    edgeIndex.reserve(2 * src.size());
    edgeIndex.insert(edgeIndex.end(), src.begin(), src.end());
    edgeIndex.insert(edgeIndex.end(), dst.begin(), dst.end());
  }

  GNNInference::GNNInference(std::string const& onnxFile) :
    _env(std::make_unique<Ort::Env>(ORT_LOGGING_LEVEL_WARNING, "GNNTrackFinder")) {
    Ort::SessionOptions so;
    so.SetIntraOpNumThreads(1);  // art schedules modules; ORT must not spawn its own threads
    so.SetInterOpNumThreads(1);
    so.SetGraphOptimizationLevel(GraphOptimizationLevel::ORT_ENABLE_ALL);
    _session = std::make_unique<Ort::Session>(*_env, onnxFile.c_str(), so);
    _mem = std::make_unique<Ort::MemoryInfo>(Ort::MemoryInfo::CreateCpu(OrtArenaAllocator, OrtMemTypeDefault));
  }

  GNNInference::~GNNInference() = default;

  void GNNInference::run(std::vector<float>& x, std::vector<int64_t>& edgeIndex,
                         std::vector<float>& edgeScore, std::vector<float>& nodeProb, size_t& nclass) {
    const int64_t nn = x.size() / kGNNNodeFeatures, ne = edgeIndex.size() / 2;
    edgeScore.clear(); nodeProb.clear(); nclass = 0;
    if (nn == 0) return;
    std::vector<int64_t> sx{nn, int64_t(kGNNNodeFeatures)}, se{2, ne};
    std::vector<Ort::Value> in;
    in.push_back(Ort::Value::CreateTensor<float>(*_mem, x.data(), x.size(), sx.data(), 2));
    in.push_back(Ort::Value::CreateTensor<int64_t>(*_mem, edgeIndex.data(), edgeIndex.size(), se.data(), 2));
    const char* inames[] = {"x", "edge_index"};
    const char* onames[] = {"edge_score", "node_prob"};
    auto out = _session->Run(Ort::RunOptions{nullptr}, inames, in.data(), 2, onames, 2);
    const float* es = out[0].GetTensorData<float>();
    edgeScore.assign(es, es + ne);
    auto shape = out[1].GetTensorTypeAndShapeInfo().GetShape();
    nclass = shape.size() == 2 ? shape[1] : 0;
    const float* np = out[1].GetTensorData<float>();
    nodeProb.assign(np, np + nn * nclass);
  }

  std::vector<std::vector<uint16_t>> gnnGroupHits(size_t nhits, std::vector<int64_t> const& edgeIndex,
                                                  std::vector<float> const& edgeScore, std::vector<float> const& nodeProb,
                                                  size_t nclass, float minNodeProb, float minEdgeScore, size_t minHits) {
    std::vector<size_t> parent(nhits);
    std::iota(parent.begin(), parent.end(), 0);
    auto find = [&](size_t i) { while (parent[i] != i) { parent[i] = parent[parent[i]]; i = parent[i]; } return i; };
    std::vector<bool> keep(nhits);
    for (size_t i = 0; i < nhits; ++i) keep[i] = nclass > 0 && nodeProb[i * nclass] >= minNodeProb;
    const size_t ne = edgeScore.size();
    for (size_t e = 0; e < ne; ++e) {
      const size_t a = edgeIndex[e], b = edgeIndex[ne + e];
      if (edgeScore[e] >= minEdgeScore && keep[a] && keep[b]) parent[find(a)] = find(b);
    }
    std::vector<std::vector<uint16_t>> groups;
    std::vector<int> gid(nhits, -1);
    for (size_t i = 0; i < nhits; ++i) {
      if (!keep[i]) continue;
      const size_t r = find(i);
      if (gid[r] < 0) { gid[r] = groups.size(); groups.emplace_back(); }
      groups[gid[r]].push_back(i);
    }
    groups.erase(std::remove_if(groups.begin(), groups.end(), [&](auto const& g) { return g.size() < minHits; }), groups.end());
    return groups;
  }
}
