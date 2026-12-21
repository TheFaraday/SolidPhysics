#include "fft.hpp"
#include<complex>
#include<iostream>
#include<cmath>
#include<algorithm>
#include<vector>
#include<random>
//parameter setting
double m = 1.0;
double M = 2.5;
double dt = 0.02;
double s_dt = 0.5;
double Number = 128;
double samplenumble = 1024;
double spring_beta = 1.0;
double a =1;
//parameter setting;
using namespace std;

class LatticeChain
{
public:
LatticeChain(int InNum) : N(InNum) 
    {
       
        PosmArr.resize(N);
        PosMArr.resize(N);
        VmArr.resize(N);
        VMArr.resize(N);
        AmArr.resize(N);
        AMArr.resize(N);
	CurTime = 0;}
  void Initialize() {
    if (N == 0) return;
    std::mt19937 gen(42);
    std::uniform_real_distribution<double> dist(-1e-3, 1e-3);

    double sum = 0.0;
    for (int i = 0; i < N; ++i) {
        PosmArr[i] = dist(gen);
        PosMArr[i] = dist(gen);
        sum += PosmArr[i] + PosMArr[i];
    }
       double mean = sum / (2.0 * N);
    for (int i = 0; i < N; ++i) {
        PosmArr[i] -= mean;
        PosMArr[i] -= mean;
    }
}

void Pushdt() {
    for (int i = 0; i < N; ++i) {
        AmArr[i] = (spring_beta / m) * (PosMArr[i] + PosMArr[(i - 1 + N) % N] - 2.0 * PosmArr[i]);
        AMArr[i] = (spring_beta / M) * (PosmArr[(i + 1) % N] + PosmArr[i] - 2.0 * PosMArr[i]);
    }
    for (int i = 0; i < N; ++i) {
        VmArr[i] += 0.5 * AmArr[i] * dt;
        VMArr[i] += 0.5 * AMArr[i] * dt;
        PosmArr[i] += VmArr[i] * dt;
        PosMArr[i] += VMArr[i] * dt;
    }
    for (int i = 0; i < N; ++i) {
        AmArr[i] = (spring_beta / m) * (PosMArr[i] + PosMArr[(i - 1 + N) % N] - 2.0 * PosmArr[i]);
        AMArr[i] = (spring_beta / M) * (PosmArr[(i + 1) % N] + PosmArr[i] - 2.0 * PosMArr[i]);
    }
    for (int i = 0; i < N; ++i) {
        VmArr[i] += 0.5 * AmArr[i] * dt;
        VMArr[i] += 0.5 * AMArr[i] * dt;
    }
    CurTime += dt;
}

vector<Complex> Merge() {
    std::vector<Complex> result(2 * N, Complex(0.0, 0.0));
    for (int i = 0; i < 2 * N; ++i) {
       if (i % 2 == 0) {
            result[i] = Complex(PosmArr[i / 2], 0.0);        }
       	else {
            result[i] = Complex(PosMArr[i / 2], 0.0);         }
    }
    result = FFT(result);
    return vector<Complex>(result.begin(), result.begin() + N);
}
   
private:
vector<double> PosmArr;
vector<double> PosMArr;
vector<double> VmArr;
vector<double> VMArr;
vector<double> AmArr;
vector<double> AMArr;
int N;
double CurTime;
};
std::vector<Complex> TakeTimePictureOnce(LatticeChain& chain) {
    int steps_per_sample = static_cast<int>(std::round(s_dt / dt)); // 25步
    for (int step = 0; step < steps_per_sample; ++step) {
        chain.Pushdt();
    }
    return chain.Merge();
}

void Draw() {
    int N = static_cast<int>(Number);
    int sample_num = static_cast<int>(samplenumble);

    std::vector<std::vector<Complex>> Chain;
    Chain.reserve(sample_num);

    LatticeChain chain(N);
    chain.Initialize();

    for (int i = 0; i < sample_num; ++i) {
        Chain.push_back(TakeTimePictureOnce(chain));
    }

 
    int SetQNum = N / 2;
    std::vector<Complex> DrawVec;
    DrawVec.reserve(sample_num);

    for (int i = 0; i < sample_num; ++i) {
        double hann = 0.5 * (1.0 - std::cos(2.0 * PI * i / (sample_num - 1)));
        DrawVec.push_back(Chain[i][SetQNum] * hann);
    }

    DrawVec = FFT(DrawVec);


    for (int r = 0; r < sample_num / 2; ++r) {
        double omega = 2.0 * PI * r / (sample_num * s_dt);
        double power = std::norm(DrawVec[r]);
        if (power > 1e-4) {
            std::cout << "omega = " << omega << " , power = " << power << "\n";
        }
    }
}
#include <fstream>

void ExportDispersionCSV(const std::string& filename = "phonon_dispersion.csv") {
    int N = static_cast<int>(Number);
    int sample_num = static_cast<int>(samplenumble);

    std::vector<std::vector<Complex>> Chain;
    Chain.reserve(sample_num);

    LatticeChain chain(N);
    chain.Initialize();

    for (int i = 0; i < sample_num; ++i) {
        Chain.push_back(TakeTimePictureOnce(chain));
    }


    std::vector<std::vector<double>> power_map(N,vector<double>(sample_num / 2, 0.0));

    for (int shift_idx = 0; shift_idx < N; ++shift_idx) {
        int q_idx = (shift_idx + N / 2) % N;
        vector<Complex> time_vec(sample_num);
        for (int i = 0; i < sample_num; ++i) {
            double hann = 0.5 * (1.0 - std::cos(2.0 * PI * i / (sample_num - 1)));
            time_vec[i] = Chain[i][q_idx] * hann;
        }

        time_vec = FFT(time_vec);

        for (int r = 0; r < sample_num / 2; ++r) {
            power_map[shift_idx][r] = norm(time_vec[r]);
        }
    }

     ofstream fout(filename);
    for (int shift_idx = 0; shift_idx < N; ++shift_idx) {
        for (int r = 0; r < sample_num / 2; ++r) {
            fout << power_map[shift_idx][r];
            if (r + 1 < sample_num / 2) fout << ",";
        }
        fout << "\n";
    }
    fout.close();
    std::cout << "Saved full dispersion map to " << filename << "\n";
}
int main()
{

ExportDispersionCSV();
	return 0;

}



