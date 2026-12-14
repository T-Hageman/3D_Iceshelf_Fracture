#ifndef CONSTITUTIVEVISCOELASTIC_H
#define CONSTITUTIVEVISCOELASTIC_H

#include <vector>
#include <iostream>
#include <Eigen/Dense>

#include "../../../Physics/Stabilisation/SUPG.h"
#include "../../BaseModel/BaseModel.h"

class ConstitutiveViscoElastic: public BaseModel{
    public:
        std::vector<std::string> DofNames_u = {"ux","uy"};
        std::string DofNames_p = "p";
        std::string DofNames_phase = "phase";
        std::vector<std::string> DofNames_stress = {"ssxx","ssyy","sszz","ssxy"};

        ConstitutiveViscoElastic(Physics& My_Physics, std::string MyName);
        ~ConstitutiveViscoElastic();

        void load(inputData& inputs, SaveDataFile& data);
        void save(SaveDataFile& data);

        void init(inputData& inputs);
        void Setup(inputData& inputs);
        void Assemble(Mat& K, Vec& f, Constrainer* cons, size_t step);
    protected:

    private:
        size_t ElemGroupIndex_stress, ElemGroupIndex_u, ElemGroupIndex_p, ElemGroupIndex_phase;
        std::vector<size_t> dofTypes_stress, dofTypes_u;
        size_t dofType_p, dofType_phase;
        size_t Step_u, Step_s, Step_p, Step_phase;

        double Shear, Bulk, Lame;
        double A, n;

        Eigen::Matrix4d DShear, DTotal, P;
        Eigen::Vector4d iVec;

        SUPG* supg;
        bool  conservative;
        bool  useSUPG;
};

void Register_TwoPhaseViscoElastic();
BaseModel* New_TwoPhaseViscoElastic(Physics& My_Physics, std::string MyNameIn);

#endif

