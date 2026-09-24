// GradBench `ba` eval for the aad tool. The input is one camera, one point, one weight and one
// feature plus the counts n, m, p; the tool builds the full problem (n cameras, m points, p
// observations, observation i -> camera i % n, point i % m) and evaluates every observation, without
// exploiting the duplication. Per-observation forward functions ba_reproj and ba_weight live in
// src/forward/gradbench/. The jacobian is wired in Session A3.
#include "gradbench/main.hpp"
#include "json.hpp"
#include <aad/aad.hpp>
#include "src/forward/gradbench/ba_reproj.hpp"
#include "src/forward/gradbench/ba_weight.hpp"

#include <vector>

namespace ba_aad {

struct Input {
  int n, m, p;
  std::vector<double> cam, x, feat;
  double w;
};

void from_json(const nlohmann::json& j, Input& in) {
  j.at("n").get_to(in.n);
  j.at("m").get_to(in.m);
  j.at("p").get_to(in.p);
  j.at("cam").get_to(in.cam);
  j.at("x").get_to(in.x);
  j.at("w").get_to(in.w);
  j.at("feat").get_to(in.feat);
}

// Every observation is evaluated (reproj_err, w_err hold all p of them), but GradBench's validator
// expects the duplication undone in the reply: {"reproj_error": {"elements": [e0, e1], "repeated": p},
// "w_err": {"element": w, "repeated": p}} -- the layout of the eval's reference output, which differs
// from the README's BAObjectiveOutput. The reply carries observation 0.
struct ObjOutput {
  int p = 0;
  std::vector<double> reproj_err, w_err;
};

void to_json(nlohmann::json& j, const ObjOutput& o) {
  j = nlohmann::json{{"reproj_error", {{"elements", {o.reproj_err[0], o.reproj_err[1]}}, {"repeated", o.p}}},
                     {"w_err", {{"element", o.w_err[0]}, {"repeated", o.p}}}};
}

struct Cam  { double v[11]; };
struct Pt   { double v[3]; };
struct Feat { double v[2]; };

struct Problem {
  int n, m, p;
  std::vector<Cam>  cams;
  std::vector<Pt>   X;
  std::vector<double> w;
  std::vector<Feat> feats;
  std::vector<int>  obs;   // 2p: camera, point

  explicit Problem(const Input& in) : n(in.n), m(in.m), p(in.p), cams(in.n), X(in.m), w(in.p, in.w), feats(in.p), obs(2 * in.p) {
    for (auto& c : cams) for (int i = 0; i < 11; ++i) c.v[i] = in.cam[i];
    for (auto& x : X) for (int i = 0; i < 3; ++i) x.v[i] = in.x[i];
    for (auto& f : feats) for (int i = 0; i < 2; ++i) f.v[i] = in.feat[i];
    for (int i = 0; i < p; ++i) { obs[2 * i] = i % n; obs[2 * i + 1] = i % m; }
  }
};

class Objective : public Function<Input, ObjOutput> {
  Problem _pb;
public:
  Objective(Input& input) : Function(input), _pb(input) {}
  void compute(ObjOutput& out) {
    out.p = _pb.p;
    out.reproj_err.resize(2 * _pb.p);
    out.w_err.resize(_pb.p);
    for (int i = 0; i < _pb.p; ++i) {
      double err[2];
      ba_reproj(_pb.cams[_pb.obs[2 * i]].v, _pb.X[_pb.obs[2 * i + 1]].v, _pb.w[i], _pb.feats[i].v, err);
      out.reproj_err[2 * i]     = err[0];
      out.reproj_err[2 * i + 1] = err[1];
      out.w_err[i] = ba_weight(_pb.w[i]);
    }
  }
};

}  // namespace ba_aad

int main(int argc, char* argv[]) {
  return generic_main(argc, argv, {{"objective", function_main<ba_aad::Objective>}});
}
