#include <Rcpp.h>
using namespace Rcpp;


//' @title 后验对数似然计算 (C++ 实现)
//'  @name log_posterior_cpp
//' @description 计算遗传连锁数据下的参数 theta 的后验对数似然值。
//' @param theta_vec 待计算的参数 theta 向量
//' @param y 观测数据向量 (y1, y2, y3, y4)
//' @return 一个包含各 theta 对应对数后验密度的数值向量
//' @export
// [[Rcpp::export]]
NumericVector log_posterior_cpp(NumericVector theta_vec, IntegerVector y) {
   int n = theta_vec.size();
   NumericVector log_p(n);
   
   double y1 = y[0];
   double y2 = y[1];
   double y3 = y[2];
   double y4 = y[3];
   
   for(int i = 0; i < n; ++i) {
     double theta = theta_vec[i];
     if (theta <= 0.0 || theta >= 1.0) {
       log_p[i] = R_NegInf; 
     } else {
       log_p[i] = y1 * log(2.0 + theta) + (y2 + y3) * log(1.0 - theta) + y4 * log(theta);
     }
   }
   return log_p;
 }
