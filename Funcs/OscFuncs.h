#ifndef _OscFuncs_h_
#define _OscFuncs_h_

#include <vector>
#include <utility>
#include <cmath>

namespace osc {

///////////////////////////////////////////////////////////////////////
// Two flavour numu disappearance model

const double L = 0.48; // Baseline in km

// deltam2 in eV^2, E in GeV, L in km
double NuMuSurv(double E,double deltam2,double theta){
  const double phase = 1.27*deltam2*L/E;
  return 1 - sin(2*theta)*sin(2*theta)*sin(phase)*sin(phase);
}

///////////////////////////////////////////////////////////////////////
// Grid of oscillation parameters, each entry is (deltam2,theta)

const std::vector<double> deltam2_v = {0.01,0.02,0.05,0.1,0.2,0.5,1.0,2.0,5.0,10.0,20.0,50.0,100.0}; // eV^2
const std::vector<double> sin22theta_v = {0.005,0.01,0.03,0.05,0.07,0.1,0.2,0.3,0.5};

std::vector<std::pair<double,double>> OscPoints(){
  std::vector<std::pair<double,double>> osc_points;
  for(double dm2 : deltam2_v)
    for(double s2 : sin22theta_v)
      osc_points.push_back({dm2,0.5*asin(sqrt(s2))});
  return osc_points;
}

}

#endif
