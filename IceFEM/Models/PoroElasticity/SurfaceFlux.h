#ifndef SURFACEFLUX_H
#define SURFACEFLUX_H

#include <vector>
#include <iostream>
#include <unordered_map>
#include <Eigen/Dense>

#include "../BaseModel/BaseModel.h"

class SurfaceFlux: public BaseModel{
    public:
        std::string DofNames_p = "pw";                   //name of wetting pressure degree of freedom

        SurfaceFlux(Physics& My_Physics, std::string MyName);
        ~SurfaceFlux();

        void load(inputData& inputs, SaveDataFile& data);
        void save(SaveDataFile& data);

        void init(inputData& inputs);
        void Setup(inputData& inputs);
        void Assemble(Mat& K, Vec& f, Constrainer* cons, size_t step);
        void Commit(int CommitType);

        bool SaveData(std::string SaveLoc, std::string DataName, size_t ElemGroup, std::vector<std::vector<double>>& Data);
        size_t hasTimeData(std::vector<std::string>& DataNames);
        void GetTimeData(std::vector<double>& DataValues);
    protected:

    private:
        size_t ElemGroupIndex_p;  //index of the element groups
        size_t dofType_p;                           // dof index for phasefield
        size_t Step_p;                      // steps in which displacements and phasefield are resolved (NOT THE SAME STEP)

        std::string FluidMatName;

        double q_in;
        double h_max, h_current, h_old;

        double density_w;
        double g = 9.81;
};

void Register_SurfaceFlux();
BaseModel* New_SurfaceFlux(Physics& My_Physics, std::string MyNameIn);

#endif

