#ifndef ALLENCAHN_H
#define ALLENCAHN_H

#include <vector>
#include <iostream>
#include <Eigen/Dense>

#include "../../../Physics/Stabilisation/SUPG.h"
#include "../../BaseModel/BaseModel.h"

class AllenCahn: public BaseModel{
    public:
        std::vector<std::string> DofNames_u = {"ux","uy"};
        std::string DofNames_phase = "phase";

        AllenCahn(Physics& My_Physics, std::string MyName);
        ~AllenCahn();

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

        double l;
        double SurfEn;
        double M;

        bool MonoLithic;

        bool useSUPG;
        SUPG* supg;
};

void Register_TwoPhaseAllenCahn();
BaseModel* New_TwoPhaseAllenCahn(Physics& My_Physics, std::string MyNameIn);

#endif

