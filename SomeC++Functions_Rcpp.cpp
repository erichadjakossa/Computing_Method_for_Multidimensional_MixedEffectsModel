// [[Rcpp::plugins(cpp11)]]
#include <math.h>
#include <RcppArmadillo.h>
using namespace Rcpp;
using namespace arma;
using namespace std;


////////////////////////////////////////////////////////
// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::export]]
arma::mat RbindCpp(arma::mat &x, arma::mat y){// rbind(x,y)
  arma::mat xt = trans(x); arma::mat yt = trans(y);// transpose of x an y matrices
  arma::mat temp(xt.n_rows,xt.n_cols+yt.n_cols);// matrix of dim nrow(xt)\times ncol(xt)+ncol(yt)
  int n = xt.n_rows*(xt.n_cols+yt.n_cols); int i = 0;
  for(int j = 0; j < n; j++){
    if(j < x.n_rows*x.n_cols){
      temp(j) = xt(i); i++;
      if(i == x.n_rows*x.n_cols){i = 0;}
    }
    else{
      temp(j) = yt(i); i++;
    }
  }
  return(trans(temp));
}

/////////////////////////////////////////////////////////////////////////////////////
// Obtains a list of coordinates from the sparse matrix by using iterators
// First calculates total number of points and, then, obtains list.
// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::export]]
arma::mat get_locations(arma::sp_mat &B){
  // Make const iterator
  arma::sp_mat::const_iterator start = B.begin();
  arma::sp_mat::const_iterator end   = B.end();
  // Calculate number of points
  int n = std::distance(start, end);
  // Kill process if no values are found (very sparse matrix)
  if (n <= 0) { Rcpp::stop("No values found!"); }
  // Build a location storage matrix
  arma::mat locs(n, 2);// umat ?
  // Create a vector to store each row information in. (Row, Col)
  arma::rowvec temp(2);// urowvec ?
  // Start collecting locations
  arma::sp_mat::const_iterator it = start;
  for(int i = 0; i < n; ++i){
    temp(0) = it.row();
    temp(1) = it.col();
    locs.row(i) = temp;
    ++it; // increment
  }
  return locs;
}


//////////////////////////////////////////////////////////////////////////////////////////////////
// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::export]]
arma::sp_mat rbindSpCpp(arma::sp_mat &a, arma::sp_mat &b){ // Function for row-binding two sparse matrices
  arma::sp_mat::const_iterator starta = a.begin();
  arma::sp_mat::const_iterator enda = a.end();
  arma::sp_mat::const_iterator startb = b.begin();
  arma::sp_mat::const_iterator endb = b.end();
  int Na = std::distance(starta, enda); // Number of non zero elements in a matrix
  int Nb = std::distance(startb, endb); // Number of non zero elements in b matrix
  // Make sure that constraints are respected
  if(Na <= 0) stop("the first matrix is a full sparse one. No values found! Fill it please");
  if(Nb <= 0) stop("the second matrix is a full sparse one. No values found! Fill it please");
  if(a.n_cols != b.n_cols) stop("Matrices mismatch their number of column !");
  // Construct locations matrix and values vector for the resulting matrix:
  // Build a location storage matrix
  arma::umat locs(Na+Nb, 2);
  // Create a vector to store each row information in. (Row, Col)
  arma::urowvec tempa(2);arma::urowvec tempb(2);
  // Build a values storage vector
  arma::vec rbindValues(Na+Nb);
  // Start collecting informations: values and its locations
  arma::sp_mat::const_iterator ita = starta;
  arma::sp_mat::const_iterator itb = startb;
  // Two needed tests
  int test = 1; // test=1 when collecting infos from 'a', and test=-1 when collecting from 'b'.
  int endaTest = 0; // endaTest=1 means that the lastest non zero element is reached for a matrix.
  arma::urowvec tempOld(2); // will be used for storing the column of the previous non zero element of the current matrix
  for(int i = 0; i < Na+Nb; ++i){
    if(test == 1){ // focus on a matrix
      tempa(0)=ita.row();tempa(1)=ita.col(); // current non zero element coordinates
      locs.row(i) = tempa;rbindValues(i)=*ita; // *ita is the non zero value
      if(*ita == nonzeros(a)[Na-1]){ // check if the current element is the last one
        endaTest = endaTest + 1;test=-1*test;}
      else{
        tempOld(1) = tempa(1);ita++; tempa(1)=ita.col();
        if(tempa(1) != tempOld(1)){test=-1*test;} // if the column changes, jumps in b matrix
      }
    }else{
      if(test == -1){ // focus on b matrix
        tempb(0)=itb.row()+a.n_rows;tempb(1)=itb.col(); // current non zero element coordinates in the final matrix
        locs.row(i) = tempb;rbindValues(i)=*itb; // *itb is the non zero value
        tempOld(1) = tempb(1);
        itb++; tempb(1)=itb.col();
        if(tempb(1) != tempOld(1)){
          if(endaTest == 1){test=1*test;}else{test=-1*test;} // if endaTest=1 remains in b matrix, else jumps in a
        }
      }
    }
  }
  // Final sparse matrix construction
  arma::sp_mat M(trans(locs), rbindValues, a.n_rows+b.n_rows, a.n_cols);
  return M;
}

//////////////////////////////////////////////////////////
// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::export]]
arma::sp_mat CbindSpCpp(arma::sp_mat &a, arma::sp_mat &b){// cbind(a,b) for sparse matrices
  if(a.n_rows != b.n_rows) Rcpp::stop("no matching dimensions");
  arma::mat locsA = get_locations(a); arma::mat locsB = get_locations(b);// locations for a and b non zero elements
  locsB.col(1) += a.n_cols;//compute locations for b non zero elements in the final matrix
  arma::mat locations = RbindCpp(locsA, locsB);// locations for the resulting matrix
  arma::umat Locations = arma::conv_to<arma::umat>::from(locations);// conversion into umat type
  arma::vec NonZeroA = nonzeros(a); arma::vec NonZeroB = nonzeros(b);// non zero for a and b
  arma::vec NonZero(NonZeroA.n_elem + NonZeroB.n_elem); int j = 0;
  for(int i = 0; i < NonZero.n_elem; i++){
    if(i < NonZeroA.n_elem){
      NonZero(i) = NonZeroA(j);
      j++; if(j == NonZeroA.n_elem) j = 0;
    }else{
      NonZero(i) = NonZeroB(j); j++;
    }
  }
  arma::sp_mat res = arma::sp_mat(trans(Locations), NonZero);// compute the resulting cbind sparse matrix
  return(res);
}


////////////////////////////////////////////////////////
// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::export]]
arma::vec toto(arma::mat &x, int &n){// extract the nth line of a matrix x
  if(n > x.n_rows) stop("impossible operation");
  arma::vec res(x.n_cols);
  for(int j = 0; j < x.n_cols; j++){res(j) = x(n,j);}
  return(res);
}

//////////////////////////////////////////////////////////
// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::export]]
arma::vec SubVec(arma::vec &V, int &N){// substracte the first N components from a vector V
  arma::vec part(N);
  for(arma::uword i = 0; i < N; ++i) part(i) = V(i);
  return(part);
}

//////////////////////////////////////////////////////////
// [[Rcpp::depends(RcppArmadillo)]]
//// [[Rcpp::export]]
arma::vec Remain(arma::vec &V, int &N){// substracte the last components apart of the N first ones from a vector V
  arma::vec part(V.n_elem - N);
  for(arma::uword i = N; i < V.n_elem; ++i) part(i-N) = V(i);
  return(part);
}

//////////////////////////////////////////////////////////
// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::export]]
arma::mat fillMat(arma::vec &x, int &n1, int &n2){// fill a n1 \times n2 matrix with components of vector x (column by column)
  arma::mat res(n1,n2); int n=n1*n2;
  for(int i=0; i<n; ++i) res[i]=x(i);
  return(res);
}

///////////////
// [[Rcpp::export]]
arma::sp_mat InvGenCppSparse(arma::sp_mat &m){// a somewhat generalized inverse for sparse matrices
  arma::mat mm(m);
  double d = det(mm);
  if(d>0.){
    arma::sp_mat res1 = InvSpCpp(m);
    return(res1);
  }else{
    arma::mat spI = eye(m.n_rows, m.n_cols);
    arma::mat NewM1 = mm + spI*1E-2;
    arma::sp_mat NewM2(NewM1);
    arma::sp_mat res2 = InvSpCpp(NewM2);
    return(res2);
  }
}

///////////////
// [[Rcpp::export]]
arma::vec SolveGenCppSparse(arma::sp_mat &m, arma::vec v){// a somewhat generalized inverse for sparse matrices
  arma::mat mm(m);
  double d = det(mm);
  if(d>0.){
    arma::vec res1 = spsolve(m, v);
    return(res1);
  }else{
    arma::mat spI = eye(m.n_rows, m.n_cols);
    arma::mat NewM1 = mm + spI*1E-2;
    arma::sp_mat NewM2(NewM1);
    arma::vec res2 = spsolve(NewM2, v);
    return(res2);
  }
}
