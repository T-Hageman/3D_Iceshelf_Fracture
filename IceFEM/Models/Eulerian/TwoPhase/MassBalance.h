#ifndef MASSBALANCE_H
#define MASSBALANCE_H

#include <vector>
#include <iostream>
#include <Eigen/Dense>

#include "../../../Physics/Stabilisation/SUPG.h"
#include "../../BaseModel/BaseModel.h"

class MassBalance: public BaseModel{
    public:
        std::vector<std::string> DofNames_u = {"ux","uy"};
        std::string DofNames_p = {"p"};
        std::string DofNames_phase = "phase";

        MassBalance(Physics& My_Physics, std::string MyName);
        ~MassBalance();

        void load(inputData& inputs, SaveDataFile& data);
        void save(SaveDataFile& data);

        void init(inputData& inputs);
        void Setup(inputData& inputs);
        void Assemble(Mat& K, Vec& f, Constrainer* cons, size_t step);
    protected:

    private:
        size_t ElemGroupIndex_phase, ElemGroupIndex_u, ElemGroupIndex_p;
        std::vector<size_t> dofTypes_u;
        size_t dofTypes_p;
        size_t dofType_phase;
        size_t Step_u, Step_p, Step_phase;

        std::string SolidMatName, FluidMatName;
        double Bulk_s, Bulk_f;

        bool  conservative;
        bool  useSUPG, useLumped;
        SUPG* supg;
};

void Register_TwoPhaseMassBalance();
BaseModel* New_TwoPhaseMassBalance(Physics& My_Physics, std::string MyNameIn);

#endif

