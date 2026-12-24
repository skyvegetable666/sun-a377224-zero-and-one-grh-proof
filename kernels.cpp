#include <iostream>
#include <vector>
#include <cassert>
using namespace std;
int main(){
 const int M=2000000;
 vector<int> r2(M+1),r0(M+1),rf(M+1);
 vector<bool> sqf(M+1,true);
 for(int i=1;i*i<=M;++i) if(i>1) for(int j=i*i;j<=M;j+=i*i)sqf[j]=false;
 r2[0]=1;
 for(int d=1;d<=M;d+=2){int b=d%4==1?4:-4;for(int m=d;m<=M;m+=d)r2[m]+=b;}
 for(int z=0;z*z<=M;++z){int k=z?2:1,shift=z*z;for(int n=shift;n<=M;++n)if((n%4==2)&&(n%5==2||n%5==3))r0[n]+=k*r2[n-shift];}
 for(int z=0;25*z*z<=M;++z){int k=z?2:1,shift=25*z*z;for(int n=shift;n<=M;++n)if((n%4==2)&&(n%5==2||n%5==3))rf[n]+=k*r2[n-shift];}
 for(int s=2;s<=M;s+=4)if(sqf[s]&&(s%5==2||s%5==3)&&rf[s]<=16)cout<<s<<" "<<r0[s]<<" "<<rf[s]<<"\n";
}
