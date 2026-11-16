#include <opencv2/geometry.hpp>
#include <chrono>
#include <cstdio>
using namespace cv;
int main(){
  Matx33d K(800,0,320,0,800,240,0,0,1);
  RNG rng(7); const int S = 200, R = 200;
  std::vector<std::vector<Point3f>> P(S); std::vector<std::vector<Point2f>> p(S);
  for (int s=0;s<S;s++){ P[s].resize(4); for(auto&X:P[s]) X=Point3f(rng.uniform(-1.f,1.f),rng.uniform(-1.f,1.f),rng.uniform(-1.f,1.f));
    projectPoints(P[s], Vec3d(0.3,-0.2,0.5), Vec3d(0.1,-0.2,6.0), K, noArray(), p[s]); }
  const int methods[] = {SOLVEPNP_P3P, SOLVEPNP_AP3P, SOLVEPNP_EPNP, SOLVEPNP_SQPNP, SOLVEPNP_LOP4P};
  const char* names[] = {"P3P","AP3P","EPNP","SQPNP","LOP4P"};
  Mat rv, tv;
  for (int m=0;m<5;m++){ double best=1e9;
    for(int rep=0;rep<5;rep++){ auto t0=std::chrono::steady_clock::now();
      for(int r=0;r<R;r++) for(int s=0;s<S;s++) solvePnP(P[s],p[s],K,noArray(),rv,tv,false,methods[m]);
      best=std::min(best,std::chrono::duration<double,std::micro>(std::chrono::steady_clock::now()-t0).count()/(R*S)); }
    printf("solvePnP %-6s %6.2f us\n", names[m], best); }
  double best=1e9;
  for(int rep=0;rep<5;rep++){ auto t0=std::chrono::steady_clock::now();
    for(int r=0;r<R;r++) for(int s=0;s<S;s++) solveLOP4P(P[s],p[s],K,noArray(),rv,tv);
    best=std::min(best,std::chrono::duration<double,std::micro>(std::chrono::steady_clock::now()-t0).count()/(R*S)); }
  printf("solveLOP4P        %6.2f us\n", best);
}
