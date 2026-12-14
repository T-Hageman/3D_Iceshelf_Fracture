#ifndef THERMALPOROUS_H
#define THERMALPOROUS_H

#include <vector>
#include <iostream>
#include <unordered_map>
#include <Eigen/Dense>

#include "../BaseModel/BaseModel.h"
#include "PoroElasticRelations.h"

class ThermalPorous: public BaseModel{
    public:
        std::string DofNames_p = "pw";                   //name of wetting pressure degree of freedom
        std::string DofNames_T = "T";                   //name of wetting pressure degree of freedom
        std::string DofName_Por = "poros";   

        ThermalPorous(Physics& My_Physics, std::string MyName);
        ~ThermalPorous();

        void load(inputData& inputs, SaveDataFile& data);
        void save(SaveDataFile& data);

        void init(inputData& inputs);
        void Setup(inputData& inputs);
        void Assemble(Mat& K, Vec& f, Constrainer* cons, size_t step);

        bool SaveData(std::string SaveLoc, std::string DataName, size_t ElemGroup, std::vector<std::vector<double>>& Data);

    protected:

    private:
        enum PorosityModel{ConstantPorosity, DOFPorosity};
        std::unordered_map<std::string, PorosityModel> PorosityModels = {
            {"Constant", ConstantPorosity},
            {"DOF", DOFPorosity}
        };

        size_t ElemGroupIndex_p, ElemGroupIndex_T, ElemGroupIndex_Por;  //index of the element groups
        size_t dofType_p, dofType_T, dofType_Por;                          // dof index for phasefield
        size_t Step_p, Step_T, Step_Por;                      // steps in which displacements and phasefield are resolved (NOT THE SAME STEP)

        std::string SolidMatName;   //name of solid material
        std::string FluidMatName;

        double density_w, density_s;
        double cp_w, cp_s;
        double conduct_w, conduct_s;

        PoroElasticRelations* PoroRelations;

        PorosityModel porosModel;
        double poros;
        double perm0;
};

void Register_ThermalPorous();
BaseModel* New_ThermalPorous(Physics& My_Physics, std::string MyNameIn);

#endif

