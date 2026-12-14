#ifndef POROELASTICFLOW_H
#define POROELASTICFLOW_H

#include <vector>
#include <iostream>
#include <unordered_map>
#include <Eigen/Dense>

#include "../BaseModel/BaseModel.h"
#include "PoroElasticRelations.h"
#include "../Materials/FluidMaterial.h"
#include "../Materials/SolidMaterial.h"
#include "../Fracture/PhaseField/PhaseFieldUtil.h"

class PoroElasticFlow: public BaseModel{
    public:
        std::vector<std::string> DofNames_u = {"ux","uy"};      //names for displacement degrees of freedom
        std::string DofNames_p = "pw";                   //name of wetting pressure degree of freedom
        std::string DofName_Por = "poros";   
        std::string DofNames_phase = "phase";

        PoroElasticFlow(Physics& My_Physics, std::string MyName);
        ~PoroElasticFlow();

        void load(inputData& inputs, SaveDataFile& data);
        void save(SaveDataFile& data);

        void init(inputData& inputs);
        void Setup(inputData& inputs);
        void Assemble(Mat& K, Vec& f, Constrainer* cons, size_t step);

        bool SaveData(std::string SaveLoc, std::string DataName, size_t ElemGroup, std::vector<std::vector<double>>& Data);

    protected:

    private:
        void Assemble_U(Vec &f, Mat &K);
        void Assemble_P(Vec &f, Mat &K);

        bool HasPF;
        PhaseFieldUtility* PF_Util;
        DamageMethods GravDam, PresDam;

        size_t ElemGroupIndex_p, ElemGroupIndex_u, ElemGroupIndex_Por, ElemGroupIndex_Phase;  //index of the element groups
        std::vector<size_t> dofTypes_u;                 // dof indices for displacements
        size_t dofType_p, dofType_por, dofType_Phase;                           // dof index for phasefield
        size_t Step_u, Step_p, Step_Por, Step_Phase;                      // steps in which displacements and phasefield are resolved (NOT THE SAME STEP)

        std::string SolidMatName;   //name of solid material
        std::string FluidMatName;
        Eigen::Vector2d g={0, -9.81};   //gravity vector

        FluidMaterial* Fluid;
        SolidMaterial* Solid;
        PoroElasticRelations* PoroRelations;

        double poros;
        double perm0;

        Eigen::Vector4d i{1,1,1,0};  // trace operator, [1 1 1 0]^T
};

void Register_PoroElasticFlow();
BaseModel* New_PoroElasticFlow(Physics& My_Physics, std::string MyNameIn);

#endif

