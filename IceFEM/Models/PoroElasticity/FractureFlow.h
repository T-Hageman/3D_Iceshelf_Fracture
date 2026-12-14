#ifndef FRACTUREFLOW_H
#define FRACTUREFLOW_H

#include <vector>
#include <iostream>
#include <unordered_map>
#include <Eigen/Dense>

#include "../BaseModel/BaseModel.h"
#include "PoroElasticRelations.h"
#include "../Fracture/PhaseField/PhaseFieldUtil.h"
#include "../Materials/FluidMaterial.h"
#include "../Materials/PhaseFieldMaterial.h"

class FractureFlow: public BaseModel{
    public:
        std::vector<std::string> DofNames_u = {"ux","uy"};      //names for displacement degrees of freedom
        std::string DofNames_p = "pw";                   //name of wetting pressure degree of freedom
        std::string DofName_Phase = "phase";  

        FractureFlow(Physics& My_Physics, std::string MyName);
        ~FractureFlow();

        void load(inputData& inputs, SaveDataFile& data);
        void save(SaveDataFile& data);

        void init(inputData& inputs);
        void Setup(inputData& inputs);
        void Commit(int CommitType);
        void Assemble(Mat& K, Vec& f, Constrainer* cons, size_t step);

        bool SaveData(std::string SaveLoc, std::string DataName, size_t ElemGroup, std::vector<std::vector<double>>& Data);

        size_t hasTimeData(std::vector<std::string>& DataNames);
        void GetTimeData(std::vector<double>& DataValues);
    protected:

    private:
        enum FlowMethods{NoFlow, UniformFlow, CubicFlow, TurbulentFlow};
        std::unordered_map<std::string, FlowMethods> FlowMethodsNames = {
            {"None", NoFlow},
            {"Uniform", UniformFlow},
            {"CubicLaw", CubicFlow},
            {"Turbulent", TurbulentFlow}
        };

        enum CrackHeightMethod{StrainCrackHeight, IntegralCrackHeight};
        std::unordered_map<std::string, CrackHeightMethod> CrackMethodsNames = {
            {"StrainBased", StrainCrackHeight},
            {"Integral", IntegralCrackHeight}
        };        

        enum FluidFluxDistributionMethod{SimpleDist, PhaseFieldDist};
        std::unordered_map<std::string, FluidFluxDistributionMethod> DistroMethodsNames = {
            {"Simple", SimpleDist},
            {"PhaseField", PhaseFieldDist}
        };         

        enum ForcingMethod{ConsistentForce, PorosityForce};
        std::unordered_map<std::string, ForcingMethod> ForcingMethodsNames = {
            {"Consistent", ConsistentForce},
            {"Porosity", PorosityForce}
        };         

        void Assemble_U(Vec &f, Mat &K);
        void Assemble_P(Vec &f, Mat &K);

        size_t ElemGroupIndex_p, ElemGroupIndex_u, ElemGroupIndex_Phase;  //index of the element groups
        std::vector<size_t> dofTypes_u;                 // dof indices for displacements
        size_t dofType_p, dofType_phase;                           // dof index for phasefield
        size_t Step_u, Step_p, Step_phase;                      // steps in which displacements and phasefield are resolved (NOT THE SAME STEP)

        std::string SolidMatName;   //name of solid material
        std::string FluidMatName;
        Eigen::Vector2d g={0, -9.81};   //gravity vector
        Eigen::Vector4d i{1,1,1,0};  // trace operator, [1 1 1 0]^T

        PoroElasticRelations* PoroRelations;
        PhaseFieldUtility* PF_Util;

        FluidMaterial* Fluid;
        PhaseFieldMaterial* Solid;

        FlowMethods FractureFlowType; 
        void GetFractureFluidFlux(double p, Eigen::Vector2d gradP, double phi, Eigen::Vector2d gradPhi, double h, Eigen::RowVectorXd dh_du, Eigen::Vector2d tangent,
            Eigen::Vector2d& q, Eigen::Vector2d& dq_dp, Eigen::Matrix2d& dq_dgradp, 
            Eigen::Vector2d& dq_dphi, Eigen::Matrix2d& dq_dgradphi, Eigen::MatrixXd& dq_dU);

        //height mapping
        bool CrackNeedsUpdate;
        void Update_Crack_Heights();
        void Update_Crack_Heights_StrainBased();
        std::vector<std::vector<double>> h_crack, h_crackOld;
        std::vector<std::vector<Eigen::RowVectorXd>> dh_crack_du;
        std::vector<std::vector<Eigen::Vector2d>> CrackNormal;
        std::vector<std::vector<Eigen::Vector2d>> CrackTangent;

        bool UseOldH;

        CrackHeightMethod HeightMethod;
        FluidFluxDistributionMethod FluxDistMethod;
        ForcingMethod ForceMethod;

        //Properties for Uniform flow enhancement
        double uniform_exp;
        double uniform_k;
        double CutOff;

        double maxCrack, minCrack;
};

void Register_FractureFlow();
BaseModel* New_FractureFlow(Physics& My_Physics, std::string MyNameIn);

#endif

