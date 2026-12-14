#ifndef CAHNHILLIARD_H
#define CAHNHILLIARD_H

#include <vector>
#include <iostream>
#include <Eigen/Dense>

#include "../../../Physics/Stabilisation/SUPG.h"
#include "../../BaseModel/BaseModel.h"

class CahnHilliard: public BaseModel{
    public:
        std::vector<std::string> DofNames_u = {"ux","uy"};
        std::vector<std::string> DofNames_phase = {"phase","mu"};

        CahnHilliard(Physics& My_Physics, std::string MyName);
        ~CahnHilliard();

        void load(inputData& inputs, SaveDataFile& data);
        void save(SaveDataFile& data);

        void init(inputData& inputs);
        void Setup(inputData& inputs);
        void Assemble(Mat& K, Vec& f, Constrainer* cons, size_t step);
    protected:

    private:
        size_t ElemGroupIndex_phase, ElemGroupIndex_u, ElemGroupIndex_mu;
        std::vector<size_t> dofTypes_u;
        std::vector<size_t> dofType_phase;
        size_t Step_u, Step_phase;

        double l;
        double SurfEn;
        double M;

        bool MonoLithic;

        bool useSUPG;
        SUPG* supg;
};

void Register_TwoPhaseCahnHilliard();
BaseModel* New_TwoPhaseCahnHilliard(Physics& My_Physics, std::string MyNameIn);

#endif

