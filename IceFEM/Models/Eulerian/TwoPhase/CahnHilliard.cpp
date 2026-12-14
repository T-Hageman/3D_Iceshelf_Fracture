#include "CahnHilliard.h"
#include "../../../Physics/physics.h"

void Register_TwoPhaseCahnHilliard(){
    ModelNames.push_back("Eulerian/CahnHilliard");
    ModelCreators.push_back(New_TwoPhaseCahnHilliard);
}

BaseModel* New_TwoPhaseCahnHilliard(Physics& My_Physics, std::string MyNameIn){
    return new CahnHilliard(My_Physics, MyNameIn);
}

CahnHilliard::CahnHilliard(Physics& My_Physics, std::string MyName): BaseModel(My_Physics, MyName){
    ModelName = "Eulerian/CahnHilliard";
}

CahnHilliard::~CahnHilliard(){
    delete supg;
}

void CahnHilliard::init(inputData& inputs){
    Setup(inputs);

    std::vector<size_t> UniqueNodes_u = mesh->ElementGroups[ElemGroupIndex_u].GetUniqueNodes();
    dofs->AddDofs(UniqueNodes_u, dofTypes_u);

    std::vector<size_t> UniqueNodes_phase = mesh->ElementGroups[ElemGroupIndex_phase].GetUniqueNodes();
    dofs->AddDofs(UniqueNodes_phase, dofType_phase[0]);

    std::vector<size_t> UniqueNodes_mu = mesh->ElementGroups[ElemGroupIndex_mu].GetUniqueNodes();
    dofs->AddDofs(UniqueNodes_mu, dofType_phase[1]);
}

void CahnHilliard::load(inputData& inputs, SaveDataFile& data){
    Setup(inputs);
}

void CahnHilliard::save(SaveDataFile& data){

}

void CahnHilliard::Setup(inputData& inputs){

    std::string EGroupName_ph, EGroupName_u, EGroupName_mu;
    inputs.GetRequired(EGroupName_ph, {"Models",MyName,"ElementGroup_phase"});
    inputs.GetRequired(EGroupName_u, {"Models",MyName,"ElementGroup_vel"});
    inputs.GetRequired(EGroupName_mu, {"Models",MyName,"ElementGroup_Mu"});

    ElemGroupIndex_phase = mesh->GetElementGroupIdx(EGroupName_ph);
    ElemGroupIndex_mu = mesh->GetElementGroupIdx(EGroupName_mu);
    ElemGroupIndex_u = mesh->GetElementGroupIdx(EGroupName_u);

    std::vector<size_t> dofSteps, dofSteps2;
    dofs->getDofTypesSteps(DofNames_u, dofTypes_u, dofSteps);
    dofs->getDofTypesSteps(DofNames_phase, dofType_phase, dofSteps2);
    if (dofSteps[0] != dofSteps[1]) throw std::invalid_argument(ModelName+" requires "+ DofNames_u[0] + " and " + DofNames_u[1] + " to be in the same solver step\n");
    if (dofSteps2[0] != dofSteps2[1]) throw std::invalid_argument(ModelName+" requires "+ DofNames_phase[0] + " and " + DofNames_phase[1] + " to be in the same solver step\n");
    Step_u = dofSteps[0];
    Step_phase = dofSteps2[0];
    if (Step_u == Step_phase){
        MonoLithic = true;
    } else {
        MonoLithic = false;
    }


    inputs.GetRequired(l, {"properties","AllenCahn","l"});
    inputs.GetRequired(SurfEn, {"properties","AllenCahn","SurfEn"});
    inputs.GetRequired(M, {"properties","AllenCahn","M"});

    useSUPG = false;
    inputs.GetOptional(useSUPG, {"Models",MyName,"supg"});
    if (useSUPG){
        supg = new SUPG(inputs);
    }
}

void CahnHilliard::Assemble(Mat& K, Vec& f, Constrainer* cons, size_t step){
    if (step == Step_phase){
        size_t ipcount = mesh->ElementGroups[ElemGroupIndex_phase].BaseElem->ipcount;
        size_t nNodes_Vel = mesh->ElementGroups[ElemGroupIndex_u].NNodes_per_elem;
        size_t nNodes_Phase = mesh->ElementGroups[ElemGroupIndex_phase].NNodes_per_elem;
        size_t nNodes_Mu = mesh->ElementGroups[ElemGroupIndex_phase].NNodes_per_elem;

        std::vector<double> w(ipcount);
        std::vector<Eigen::RowVectorXd> Nv(ipcount); for (size_t ip=0; ip<ipcount;  ip++) Nv[ip].resize(nNodes_Vel); 
        std::vector<Eigen::MatrixXd> Gv(ipcount); for (size_t ip=0; ip<ipcount;  ip++) Gv[ip].resize(2, nNodes_Vel); 
        Eigen::MatrixXd Nvxvy(2,2*nNodes_Vel);

        std::vector<Eigen::RowVectorXd> Nph(ipcount); for (size_t ip=0; ip<ipcount;  ip++) Nph[ip].resize(nNodes_Phase); 
        std::vector<Eigen::MatrixXd> Gph(ipcount); for (size_t ip=0; ip<ipcount;  ip++) Gph[ip].resize(2, nNodes_Phase); 
        std::vector<Eigen::MatrixXd> G2ph(ipcount); for (size_t ip=0; ip<ipcount;  ip++) G2ph[ip].resize(3, nNodes_Phase); 

        std::vector<Eigen::RowVectorXd> Nmu(ipcount); for (size_t ip=0; ip<ipcount;  ip++) Nmu[ip].resize(nNodes_Mu); 
        std::vector<Eigen::MatrixXd> Gmu(ipcount); for (size_t ip=0; ip<ipcount;  ip++) Gmu[ip].resize(2, nNodes_Mu); 
        std::vector<Eigen::MatrixXd> G2mu(ipcount); for (size_t ip=0; ip<ipcount;  ip++) G2mu[ip].resize(3, nNodes_Mu); 

        Eigen::RowVectorXd  Nstab_ph(nNodes_Phase), Nstab_mu(nNodes_Mu); 
        Eigen::MatrixXd     Gstab_ph(2, nNodes_Phase), Gstab_mu(2, nNodes_Mu);  

        std::vector<size_t> El_Vel(nNodes_Vel), El_Phase(nNodes_Phase), El_Mu(nNodes_Mu);

        std::vector<PetscInt> dofsU(2*nNodes_Vel), dofsPhase(nNodes_Phase), dofsMu(nNodes_Mu);

        Eigen::VectorXd U(2*nNodes_Vel), Phase(nNodes_Phase), dPhase(nNodes_Phase), Mu(nNodes_Mu);
        double dXdt = physics->timeScheme->du_dt;

        Eigen::VectorXd F_Phase(nNodes_Phase), F_Mu(nNodes_Mu);
        Eigen::MatrixXd K_PhasePhase(nNodes_Phase, nNodes_Phase); 
        Eigen::MatrixXd K_PhaseMu(nNodes_Phase, nNodes_Mu); 
        Eigen::MatrixXd K_MuPhase(nNodes_Mu, nNodes_Phase); 
        Eigen::MatrixXd K_MuMu(nNodes_Mu, nNodes_Mu); 
        Eigen::MatrixXd K_PhaseVel(nNodes_Phase, 2*nNodes_Vel); 

        double supg_scale = 0;

        for (size_t el = 0; el < mesh->ElementGroups[ElemGroupIndex_phase].NElems; el++){
            mesh->getShapeGrads(ElemGroupIndex_u, el, El_Vel, Nv, Gv, w);
            mesh->getShapeGrads(ElemGroupIndex_phase, el, El_Phase, Nph, Gph, G2ph, w);
            mesh->getShapeGrads(ElemGroupIndex_mu, el, El_Mu, Nmu, Gmu, G2mu, w);

            if (useSUPG){
                supg_scale = supg->getScale(w);
            }

            dofs->getDofForNodes(El_Vel, dofTypes_u, dofsU);
            dofs->getDofForNodes(El_Phase, dofType_phase[0], dofsPhase);
            dofs->getDofForNodes(El_Mu, dofType_phase[1], dofsMu);
 
            physics->StateVectors[Step_u].GetValues(dofsU, U);
            physics->StateVectors[Step_phase].GetValues(dofsPhase, Phase);
            physics->StateVectors[Step_phase].GetValues(dofsMu, Mu);
            physics->dStateVectors[Step_phase].GetValues(dofsPhase, dPhase);

            F_Phase.setZero();
            F_Mu.setZero();
            K_PhasePhase.setZero();
            K_PhaseVel.setZero();
            K_PhaseMu.setZero();
            K_MuPhase.setZero();
            K_MuMu.setZero();

            for (size_t ip = 0; ip < ipcount; ip++){
                // special matrices
                Nvxvy.setZero(); Nvxvy(0,Eigen::seq(0,nNodes_Vel-1)) = Nv[ip]; Nvxvy(1,Eigen::seq(nNodes_Vel,2*nNodes_Vel-1)) = Nv[ip];
                if (useSUPG){
                    supg->GetStabilised(Nph[ip], Gph[ip], G2ph[ip], Nv[ip], Gv[ip], U, supg_scale, M, Nstab_ph, Gstab_ph);
                    supg->GetStabilised(Nmu[ip], Gmu[ip], G2mu[ip], Nv[ip], Gv[ip], U, supg_scale, SurfEn/l, Nstab_mu, Gstab_mu);
                } else {
                    Nstab_ph = Nph[ip];
                    Gstab_ph = Gph[ip];
                    Nstab_mu = Nmu[ip];
                    Gstab_mu = Gmu[ip];
                }

                // Capacity terms
                F_Phase += w[ip]*Nstab_ph.transpose()*Nph[ip]*dPhase;
                K_PhasePhase += w[ip]*Nstab_ph.transpose()*Nph[ip]*dXdt;

                F_Mu   += w[ip]*Nstab_mu.transpose()*Nmu[ip]*Mu;
                K_MuMu += w[ip]*Nstab_mu.transpose()*Nmu[ip];

                //convection term
                F_Phase += -w[ip]*Gstab_ph.transpose()*(Nvxvy*U)*(Nph[ip]*Phase);
                K_PhasePhase += -w[ip]*Gstab_ph.transpose()*(Nvxvy*U)*Nph[ip];
                K_PhaseVel += -w[ip]*Gstab_ph.transpose()*Nvxvy*(Nph[ip]*Phase);

                //interfacial energy terms   (using energy function F=(theta-1)^2*theta^2)
                double theta = Nph[ip]*Phase;
                //double F = std::pow(1.0-theta, 2)*std::pow(theta, 2);
                double dF = 2.0*theta*std::pow(1.0-theta, 2)-2.0*(1.0-theta)*std::pow(theta, 2);
                double ddF = -8.0*theta*(1.0-theta) + 2.0*std::pow(1-theta, 2) + 2.0*std::pow(theta, 2);

                F_Mu += -SurfEn/l*w[ip]*Nstab_mu.transpose()*dF;
                K_MuPhase += -SurfEn/l*w[ip]*Nstab_mu.transpose()*Nph[ip]*ddF;

                //interface resistance term
                F_Mu      += -w[ip]*SurfEn*l*Gstab_mu.transpose()*Gph[ip]*Phase;
                K_MuPhase += -w[ip]*SurfEn*l*Gstab_mu.transpose()*Gph[ip];

                //diffusivity term
                F_Phase   += w[ip]*M*Gstab_ph.transpose()*Gmu[ip]*Mu;
                K_PhaseMu += w[ip]*M*Gstab_ph.transpose()*Gmu[ip];
            }
            VecAdd(f, dofsPhase, F_Phase);
            VecAdd(f, dofsMu, F_Mu);
            MatAdd(K, dofsPhase, dofsPhase, K_PhasePhase);
            MatAdd(K, dofsPhase, dofsMu,    K_PhaseMu);
            MatAdd(K, dofsMu,    dofsPhase, K_MuPhase);
            MatAdd(K, dofsMu,    dofsMu,    K_MuMu);
            if (MonoLithic) MatAdd(K, dofsPhase, dofsU, K_PhaseVel);
        }
    }
}