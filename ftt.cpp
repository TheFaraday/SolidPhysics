#include "fft.hpp"

Complex I_UNIT(0.0,1.0);
using namespace std;
void BitReverse(vector<Complex>& InArr)
{
	int size = InArr.size();
	double k = log2(size);
	if(fmod(k,1.0)!=0)
	{
		return;
	}
	for(int i=0;i<size;i++)
	{
		int tmp =i;
		int result = 0;
		for(int j= 0;j<k;j++)
		{
			result<<=1;
			result|=(tmp&1);
			tmp>>=1;

		}
		if(i<result)
		{
			swap(InArr[i],InArr[result]);
		}
	
	}
}
vector<Complex> FFT(vector<Complex> InArr)
{
  int size = InArr.size();
  double k = log2(size);
  if(fmod(k,1.0)!=0||size<2)
  {
		return InArr;
  }
  BitReverse(InArr);
  int index;
  Complex RotateFactor(0.0,0.0);
  for(int len=2, half =1;len<=size;len*=2,half*=2)
  {
	  for(int j =0;j<size/len;j++)
	  {
		  
		  for(int i = 0;i<half;i++)
		  {
		     index = j*len+i;
		   RotateFactor = exp(-I_UNIT*2.0*static_cast<double>(i)*PI/static_cast<double>(len));
                   Complex u = InArr[index];

                   Complex v = InArr[index+half];

                  InArr[index]=u+RotateFactor*v;
       
                  InArr[index+half]=u-RotateFactor*v;

		  }
	  }
  }
 return InArr;
}


