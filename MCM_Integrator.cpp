#include <iostream>
#include <random>
#include <functional> // For passing the math function h(x) and creating lambdas
#include <vector>
#include <cmath>
#include <numbers>    // For std::numbers::pi
#include <iomanip>

namespace MonteCarlo {
    template <typename Funct>
    double integrate_simple(Funct h, double a, double b, int n_samples, std::mt19937& g){
        std::uniform_real_distribution<double> unif(a,b);
        double Sum = 0;
        for(int i = 0; i < n_samples; i ++){
            double u = unif(g);
            Sum += h(u);
        }
        return (b-a)*(Sum/n_samples); // I = (b-a)*E[h(X)]

    }
    // Stratified sampling reduces variance, because local variance <= global.
    template <typename Funct>
    double integrate_stratified(Funct h, double a, double b, int n_samples, int k_strata, std::mt19937& g){
        double Stratified_AVG = 0; // this is the stratified avg for each strata, updated for each strata 
        double width = (b-a)/k_strata; // use this for width*Strat_AVG, accumulate in "integral" before reseting Strat_AVG
        int samps_per_strat = n_samples/k_strata; // number of h(X)'s per strata
        double integral = 0;
        for (int bin = 0; bin < k_strata; bin ++){ // for each bin/subinterval/strata
            double strata_start = a + bin*width; // recall: width is the length of each strata
            double strata_end = strata_start + width;
            std::uniform_real_distribution<double> unif(strata_start,strata_end);
            for (int pull = 0; pull < samps_per_strat; pull++){ // take our samples from this bin
                double u = unif(g);
                double h_val = h(u);
                Stratified_AVG += h_val/samps_per_strat; // we can do this cause samps_per_strat is constant throughout loop
            }
            integral += width* Stratified_AVG; // accumilate contribution from current strata
            Stratified_AVG = 0; // reset for the next strata
        }
        return integral;

    }

    // Importance Sampling minimizes variance of Integral estimator:
    // int(f*h.dx) = Exp( h(X) )_uniform. where f is uniform dist. Multiply by distribution g and divide by it:
    // We have int(f*h.dx)= int(g*(f*h/g).dx) = Exp( f(X)*h(X)/g(X) )_g = 1/(b-a) * Exp( h(X)/g(X) )_g, where g is our proposal dist.
    // Variance is minimized if g ~ h*f, which means g must look like h. (check proofs from variance definitions)
    // Variance is reduced with g as dist, but now the domain is biased where g is large, so we counteract this bias...
    //... by multiplying the contribution h(X) by f/g. if g > unif, we shrink contribution, if g<unif, we stretch.

};
using std::cout, std::endl;

int main() {
    
    std::function<double(double)> h = [] (double x){ // LAMBDA FUNCTION using <functional>
        return 4*std::sqrt(1 - x*x);
    };
    int N = 100000; // Samples
    int K = 10000; // Strata
    std::random_device rd;
    std::mt19937 gen(rd()); // mt19937 is expensive, do it before calling functions, and pass a reference.
    std::mt19937& g = gen; // reference to be passed into the following functions:


    long double Simple_integral = MonteCarlo::integrate_simple(h, 0, 1, N, g);
    long double Stratified_integral = MonteCarlo::integrate_stratified(h, 0, 1, N, K, g);

    cout << "SIMPLE SAMPLING VS STRATIFIED WITH 10 STRATA: APPROXIMATION OF PI" << endl;
    cout <<"_______________________________________________________________________"<< endl;
    cout << "\nSimple Sampling estimate with " << N << " samples: " << Simple_integral << endl;
    cout << "Simple Sampling error: " << (long double)std::abs(std::numbers::pi - Simple_integral) << endl;
    cout << "\nStratified Sampling estimate with " << N << " samples: " << Stratified_integral << endl;
    cout << "Stratified sampling error: " << (long double)std::abs(std::numbers::pi - Stratified_integral) << endl;
    
    // 5. Compare the variances/errors. Stratified should be significantly better.
    
    return 0;
}