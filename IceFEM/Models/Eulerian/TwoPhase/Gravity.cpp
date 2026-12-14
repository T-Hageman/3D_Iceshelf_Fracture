#include "Gravity.h"
#include "../../../Physics/physics.h"

void Register_TwoPhaseGravity(){
    ModelNames.push_back("Eulerian/Gravity");
    ModelCreators.push_back(New_TwoPhaseGravity);
}
BaseModel* New_TwoPhaseGravity(Physics& My_Physics, std::string MyNameIn){
    return new Gravity(My_Physics, MyNameIn);
}

Gravity::Gravity(Physics& My_Physics, std::string MyName): BaseModel(My_Physics, MyName){
    ModelName = "Eulerian/Gravity";
}

Gravity::~Gravity(){
    delete supg;
}

void Gravity::init(inputData& inputs){
    Setup(inputs);

    std::vector<size_t> UniqueNodes_u = mesh->ElementGroups[ElemGroupIndex_u].GetUniqueNodes();
    dofs->AddDofs(UniqueNodes_u, dofTypes_u);

    std::vector<size_t> UniqueNodes_phase = mesh->ElementGroups[ElemGroupIndex_phase].GetUniqueNodes();
    dofs->AddDofs(UniqueNodes_phase, dofType_phase);
}

void Gravity::load(inputData& inputs, SaveDataFile& data){
    Setup(inputs);
}

void Gravity::save(SaveDataFile& data){

}

void Gravity::Setup(inputData& inputs){
    std::string EGroupName_ph, EGroupName_u;
    inputs.GetRequired(EGroupName_ph, {"Models",MyName,"ElementGroup_phase"});
    inputs.GetRequired(EGroupName_u, {"Models",MyName,"ElementGroup_vel"});

    ElemGroupIndex_u = mesh->GetElementGroupIdx(EGroupName_u);
    ElemGroupIndex_phase = mesh->GetElementGroupIdx(EGroupName_ph);
 
    std::vector<size_t> dofSteps;
    dofs->getDofTypesSteps(DofNames_u, dofTypes_u, dofSteps);
    if (dofSteps[0] != dofSteps[1]) throw std::invalid_argument(ModelName+" requires "+ DofNames_u[0] + " and " + DofNames_u[1] + " to be in the same solver step\n");
    Step_u = dofSteps[0];

    dofs->getDofTypesSteps(DofNames_phase, dofType_phase, Step_phase);

    std::string SolidMatName; inputs.GetRequired(SolidMatName, {"Models",MyName,"Solid"});
    std::string FluidMatName; inputs.GetRequired(FluidMatName, {"Models",MyName,"Fluid"});

    inputs.GetRequired(rho_s, {"properties",SolidMatName,"Density"});
    inputs.GetRequired(rho_f, {"properties",FluidMatName,"Density"});

    useSUPG = false;
    inputs.GetOptional(useSUPG, {"Models",MyName,"supg"});

    if (useSUPG){
        supg = new SUPG(inputs);
    }
}

void Gravity::Assemble(Mat& K, Vec& f, Constrainer* cons, size_t step){
    if (step == Step_u){
        size_t ipcount = mesh->ElementGroups[ElemGroupIndex_phase].BaseElem->ipcount;
        size_t nNodes_Vel = mesh->ElementGroups[ElemGroupIndex_u].NNodes_per_elem;
        size_t nNodes_Phase = mesh->ElementGroups[ElemGroupIndex_phase].NNodes_per_elem;

        std::vector<double> w(ipcount);

        std::vector<Eigen::RowVectorXd> Nv(ipcount); for (size_t ip=0; ip<ipcount;  ip++) Nv[ip].resize(nNodes_Vel); 
        std::vector<Eigen::MatrixXd> Gv(ipcount); for (size_t ip=0; ip<ipcount;  ip++) Gv[ip].resize(2, nNodes_Vel); 
        std::vector<Eigen::MatrixXd> G2v(ipcount); for (size_t ip=0; ip<ipcount;  ip++) G2v[ip].resize(3, nNodes_Vel); 
        std::vector<Eigen::RowVectorXd> Nph(ipcount); for (size_t ip=0; ip<ipcount;  ip++) Nph[ip].resize(nNodes_Phase); 
        std::vector<Eigen::MatrixXd> Gph(ipcount); for (size_t ip=0; ip<ipcount;  ip++) Gph[ip].resize(2, nNodes_Phase); 
        std::vector<size_t> El_Vel(nNodes_Vel), El_Phase(nNodes_Phase);
        std::vector<PetscInt> dofsU(2*nNodes_Vel), dofsUy(nNodes_Vel), dofsPhase(nNodes_Phase);

        Eigen::VectorXd U(2*nNodes_Vel);

        double supg_scale = 0;
        Eigen::RowVectorXd Nstab_v(nNodes_Vel);
        Eigen::MatrixXd dNSUPG_dU(nNodes_Vel, 2*nNodes_Vel);
        Eigen::VectorXd Phase(nNodes_Phase);

        Eigen::VectorXd F_Uy(nNodes_Vel);
        Eigen::MatrixXd K_UU(nNodes_Vel, 2*nNodes_Vel);

        for (size_t el = 0; el < mesh->ElementGroups[ElemGroupIndex_u].NElems; el++){
            mesh->getShapeGrads(ElemGroupIndex_u, el, El_Vel, Nv, Gv, G2v, w);
            mesh->getShapeGrads(ElemGroupIndex_phase, el, El_Phase, Nph, Gph, w);

            dofs->getDofForNodes(El_Vel, dofTypes_u[1], dofsUy);
            dofs->getDofForNodes(El_Phase, dofType_phase, dofsPhase);
            physics->StateVectors[Step_phase].GetValues(dofsPhase, Phase);

            dofs->getDofForNodes(El_Vel, dofTypes_u, dofsU);
            physics->StateVectors[Step_u].GetValues(dofsU, U);
            if (useSUPG){
                supg_scale = supg->getScale(w);
            }

            F_Uy.setZero();
            K_UU.setZero();
            for (size_t ip = 0; ip < ipcount; ip++){
                double phi = Nph[ip]*Phase; phi = std::max(0.0,std::min(1.0,phi));
                double rho = rho_s*phi*phi+rho_f*(1-phi)*(1-phi);
                
                F_Uy += -w[ip]*rho*g*Nv[ip].transpose();

                if (useSUPG){
                    supg->GetStabilised(Nv[ip], Gv[ip], G2v[ip], Nv[ip], Gv[ip], U, supg_scale, 1.0e-3/rho, Nstab_v, dNSUPG_dU);
                    F_Uy += -w[ip]*rho*g*Nstab_v.transpose();
                    K_UU += -w[ip]*rho*g*dNSUPG_dU.transpose();
                }
            }
            VecAdd(f, dofsUy, F_Uy);
            MatAdd(K, dofsUy, dofsU, K_UU);
        }
    }
}