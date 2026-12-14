#ifndef CONSTITUTIVELINEARELASTIC_H
#define CONSTITUTIVELINEARELASTIC_H

#include <vector>
#include <iostream>
#include <Eigen/Dense>

#include "../../../Physics/Stabilisation/SUPG.h"
#include "../../BaseModel/BaseModel.h"

class ConstitutiveLinearElastic: public BaseModel{
    public:
        std::vector<std::string> DofNames_u = {"ux","uy"};
        std::string DofNames_p = "p";
        std::string DofNames_phase = "phase";
        std::vector<std::string> DofNames_stress = {"ssxx","ssyy","sszz","ssxy"};

        ConstitutiveLinearElastic(Physics& My_Physics, std::string MyName);
        ~ConstitutiveLinearElastic();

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

        Eigen::Matrix4d D;
        Eigen::Vector4d iVec;

        SUPG* supg;
        bool  conservative;
        bool  useSUPG;
};

void Register_ConstitutiveLinearElastic();
BaseModel* New_ConstitutiveLinearElastic(Physics& My_Physics, std::string MyNameIn);

#endif

