// boundary data outside the star: adaptive Dormand-Prince 5(4) in r, inward
#include <complex>
#include <cmath>
#include <algorithm>
typedef std::complex<double> C;
template<class F> void dp(F f,double a,double b,C*y,int n,double tol){
 static const double c[7]={0,.2,.3,.8,8./9,1,1},A[7][6]={{0},{.2},{3./40,9./40},{44./45,-56./15,32./9},{19372./6561,-25360./2187,64448./6561,-212./729},{9017./3168,-355./33,46732./5247,49./176,-5103./18656},{35./384,0,500./1113,125./192,-2187./6784,11./84}},
 e[7]={71./57600,0,-71./16695,71./1920,-17253./339200,22./525,-1./40};
 double x=a,h=(b-a)*1e-4; C k[7][2],z[2]; long it=0;
 while((b-x)*(b-a)>0&&it++<20000000){ if(std::abs(h)>std::abs(b-x))h=b-x;
  for(int s=0;s<7;s++){for(int i=0;i<n;i++){z[i]=y[i];for(int j=0;j<s;j++)z[i]+=h*A[s][j]*k[j][i];} f(x+c[s]*h,z,k[s]);}
  double er=0;for(int i=0;i<n;i++){C d=0;for(int j=0;j<7;j++)d+=h*e[j]*k[j][i]; er=std::max(er,std::abs(d)/(tol*std::max(std::abs(z[i]),std::abs(y[0])*(i&&n>1?1e-6:1.)+1e-300)));}
  if(er<=1){x+=h;for(int i=0;i<n;i++)y[i]=z[i];} h*=std::min(4.,std::max(.2,.9*std::pow(er+1e-30,-.2)));}
}
extern "C" void rw(double M,double L,double*chi,double ri,double r,double*y,double tol){C c(chi[0],chi[1]);C*Y=(C*)y;
 dp([&](double x,C*u,C*d){d[0]=u[1];d[1]=(-(2*M/(x*x)+C(0,2)*c)*u[1]+(L/(x*x)-6*M/(x*x*x))*u[0])/(1-2*M/x);},ri,r,Y,2,tol);}
extern "C" void ric(double M,double L,double*z,double ri,double r,double*y,double tol){C c(z[0],z[1]);C z2=c*c;
 dp([&](double x,C*u,C*d){double F=1-2*M/x;d[0]=(-(z2-F*(1+L/(x*x)+2*M/(x*x*x)))-u[0]*u[0])/F;},ri,r,(C*)y,1,tol);}
// u=e^{ik r*} g : g''+2ik g'+(z^2-k^2-F(1+L/x^2+2M/x^3))g=0 (derivatives in r*), y=(g, dg/dr*)
extern "C" void lin(double M,double L,double*zk,double ri,double r,double*y,double tol){C z(zk[0],zk[1]),k(zk[2],zk[3]);C q=z*z-k*k;
 dp([&](double x,C*u,C*d){double F=1-2*M/x;d[0]=u[1]/F;d[1]=(-C(0,2)*k*u[1]-(q-F*(1+L/(x*x)+2*M/(x*x*x)))*u[0])/F;},ri,r,(C*)y,2,tol);}
