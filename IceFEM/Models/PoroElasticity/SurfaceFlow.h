#ifndef SURFACEFLOW_H
#define SURFACEFLOW_H

#include <vector>
#include <iostream>
#include <unordered_map>
#include <Eigen/Dense>

#include "../BaseModel/BaseModel.h"
#include "PoroElasticRelations.h"
#include "../Materials/FluidMaterial.h"

class SurfaceFlow: public BaseModel{
    public:
        std::string DofNames_p = "pw";                   //name of wetting pressure degree of freedom
        std::string DofName_q = "qsurf";
        std::vector<std::string> DofNames_u = {"ux","uy"};      //names for displacement degrees of freedom

        SurfaceFlow(Physics& My_Physics, std::string MyName);
        ~SurfaceFlow();

        void load(inputData& inputs, SaveDataFile& data);
        void save(SaveDataFile& data);

        void init(inputData& inputs);
        void Setup(inputData& inputs);
        void Assemble(Mat& K, Vec& f, Constrainer* cons, size_t step);

        bool SaveData(std::string SaveLoc, std::string DataName, size_t ElemGroup, std::vector<std::vector<double>>& Data);

    protected:

    private:
        size_t ElemGroupIndex_p, ElemGroupIndex_q, ElemGroupIndex_u;  //index of the element groups
        size_t dofType_p, dofType_q;                           // dof index for phasefield
        std::vector<size_t> dofTypes_u;                 // dof indices for displacements
        size_t Step_p, Step_u;                      // steps in which displacements and phasefield are resolved (NOT THE SAME STEP)

        FluidMaterial* Fluid; //fluid material object

        double g = 9.81;
};

void Register_SurfaceFlow();
BaseModel* New_SurfaceFlow(Physics& My_Physics, std::string MyNameIn);

#endif

