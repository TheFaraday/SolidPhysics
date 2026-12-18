#include<iostream>
#include<fstream>
#include<cmath>
#include<vector>
#include<omp.h>
//参数设定区
const double E_Min=-6;
const double E_Max=6;
const int GramPace = 200;
const int BinNumber = 120;
const double PI = acos(-1.0);
const double dk = (2.0*PI)/GramPace;
const double LatticeLength =1;
const double dE = (E_Max - E_Min) / BinNumber;
//参数设定区
using namespace std;

double CaculateEnergy(double xPos,double yPos,double zPos)
{
	double result;
	result = -2*(cos(xPos*LatticeLength)+cos(yPos*LatticeLength)+cos(zPos*LatticeLength));
	return result;


}
void BuildTBModel( )
{
	double start_time =omp_get_wtime(); 

	ofstream gdensity_file("gDensity.csv");
	gdensity_file<<"E,g"<<"\n";

	int BoxNumber = 0;
	vector<long long> Box(BinNumber+1,0);
#pragma omp parallel reduction(+:BoxNumber) 
{
	vector<long long> Local_Box(BinNumber+1,0);
#pragma omp for collapse(3) schedule(static)
	for(int z=0;z<GramPace;z++)
	{

		for(int y = 0;y<GramPace;y++)
		{
			for(int x =0;x<GramPace;x++)
			{
				double kx = -PI+x*dk;
				double ky = -PI+y*dk;
				double kz = -PI+z*dk;
				BoxNumber++;
				double E = 0;
				E=CaculateEnergy(kx,ky,kz);	
				Local_Box[static_cast<int>((E-E_Min)/(E_Max-E_Min)*BinNumber+0.5)]++;
				}
		
		}
	}
#pragma omp critical
       	   {
	for(int i  = 0;i<=BinNumber;i++)
	       {
		Box[i]+=Local_Box[i];

        	}
            }

}

 for (int i = 0; i <= BinNumber; i++) {
        double E_center = E_Min + i  * dE;
        gdensity_file << E_center << "," << Box[i] << "\n";
    }

        double end_time= omp_get_wtime();
	cout<<"总时间是："<<end_time-start_time<<" "<<"总态数为："<<BoxNumber<<"\n";





}

void DrawBandStructure()
{
	ofstream bd_structure("BandStructure.csv");
	bd_structure<<"x,y,E"<<"\n";
	for(int y = 0;y<GramPace;y++)
		{
			for(int x =0;x<GramPace;x++)
			{
				double kx = -PI+x*dk;
				double ky = -PI+y*dk;
				double kz = 0;
				double E = 0;
				E=CaculateEnergy(kx,ky,kz);
				bd_structure<<kx<<","<<ky<<","<<E<<"\n";

						}
		
		}


}

int main()
{
  BuildTBModel();
  DrawBandStructure();
  return 0;

}
