#ifndef MOMENTUMBALANCE_H
#define MOMENTUMBALANCE_H

#include <vector>
#include <iostream>
#include <Eigen/Dense>

#include "../../../Physics/Stabilisation/SUPG.h"
#include "../../../Physics/Stabilisation/isotropicDiff.h"
#include "../../BaseModel/BaseModel.h"

class MomentumBalance: public BaseModel{
    public:
        std::vector<std::string> DofNames_u = {"ux","uy"};
        std::vector<std::string> DofNames_stress = {"ssxx","ssyy","sszz","ssxy"};
        std::string DofNames_phase = "phase", Dofname_pf = "p";

        MomentumBalance(Physics& My_Physics, std::string MyName);
        ~MomentumBalance();

        void load(inputData& inputs, SaveDataFile& data);
        void save(SaveDataFile& data);

        void init(inputData& inputs);
        void Setup(inputData& inputs);
        void Assemble(Mat& K, Vec& f, Constrainer* cons, size_t step);
    protected:

    private:
        size_t ElemGroupIndex_phase, ElemGroupIndex_u, ElemGroupIndex_stress, ElemGroupIndex_p;
        std::vector<size_t> dofTypes_u, dofTypes_stress;
        size_t dofType_phase, dofType_pf;
        size_t Step_u, Step_phase, Step_stress, Step_p;

        std::string SolidMatName, FluidMatName;
        double rho_s, rho_f;
        double visc, bulk_f;

        Eigen::Matrix4d Df;
        SUPG* supg;
        bool  conservative, IncludeAdvection;
        bool  useSUPG, useLumped, useIsoDiff;
};

void Register_TwoPhaseMomentum();
BaseModel* New_TwoPhaseMomentum(Physics& My_Physics, std::string MyNameIn);

#endif

