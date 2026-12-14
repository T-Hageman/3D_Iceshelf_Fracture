#ifndef GRAVITY_H
#define GRAVITY_H

#include <vector>
#include <iostream>
#include <Eigen/Dense>

#include "../../../Physics/Stabilisation/SUPG.h"
#include "../../BaseModel/BaseModel.h"

class Gravity: public BaseModel{
    public:
        std::vector<std::string> DofNames_u = {"ux","uy"};
        std::string DofNames_phase = "phase";

        Gravity(Physics& My_Physics, std::string MyName);
        ~Gravity();

        void load(inputData& inputs, SaveDataFile& data);
        void save(SaveDataFile& data);

        void init(inputData& inputs);
        void Setup(inputData& inputs);
        void Assemble(Mat& K, Vec& f, Constrainer* cons, size_t step);
    protected:

    private:
        size_t ElemGroupIndex_phase, ElemGroupIndex_u;
        std::vector<size_t> dofTypes_u;
        size_t dofType_phase;
        size_t Step_u, Step_phase;

        double rho_s, rho_f;
        double g=-9.81;

        bool  useSUPG;
        SUPG* supg;
};

void Register_TwoPhaseGravity();
BaseModel* New_TwoPhaseGravity(Physics& My_Physics, std::string MyNameIn);

#endif

