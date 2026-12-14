#include "MassBalance.h"
#include "../../../Physics/physics.h"

void Register_TwoPhaseMassBalance(){
    ModelNames.push_back("Eulerian/MassBalance");
    ModelCreators.push_back(New_TwoPhaseMassBalance);
}
BaseModel* New_TwoPhaseMassBalance(Physics& My_Physics, std::string MyNameIn){
    return new MassBalance(My_Physics, MyNameIn);
}

MassBalance::MassBalance(Physics& My_Physics, std::string MyName): BaseModel(My_Physics, MyName){
    ModelName = "Eulerian/MassBalance";
}

MassBalance::~MassBalance(){
    delete supg;
}

void MassBalance::init(inputData& inputs){
    Setup(inputs);

    std::vector<size_t> UniqueNodes_u = mesh->ElementGroups[ElemGroupIndex_u].GetUniqueNodes();
    dofs->AddDofs(UniqueNodes_u, dofTypes_u);

    std::vector<size_t> UniqueNodes_phase = mesh->ElementGroups[ElemGroupIndex_phase].GetUniqueNodes();
    dofs->AddDofs(UniqueNodes_phase, dofType_phase);

    std::vector<size_t> UniqueNodes_p = mesh->ElementGroups[ElemGroupIndex_p].GetUniqueNodes();
    dofs->AddDofs(UniqueNodes_p, dofTypes_p);
}

void MassBalance::load(inputData& inputs, SaveDataFile& data){
    Setup(inputs);
}

void MassBalance::save(SaveDataFile& data){

}

void MassBalance::Setup(inputData& inputs){
    std::string EGroupName_ph, EGroupName_u, EGroupName_s, EGroupName_p;
    inputs.GetRequired(EGroupName_ph, {"Models",MyName,"ElementGroup_phase"});
    inputs.GetRequired(EGroupName_u, {"Models",MyName,"ElementGroup_vel"});
    inputs.GetRequired(EGroupName_p, {"Models",MyName,"ElementGroup_p"});

    ElemGroupIndex_u = mesh->GetElementGroupIdx(EGroupName_u);
    ElemGroupIndex_p = mesh->GetElementGroupIdx(EGroupName_p);
    ElemGroupIndex_phase = mesh->GetElementGroupIdx(EGroupName_ph);

    std::vector<size_t> dofSteps;
    dofs->getDofTypesSteps(DofNames_u, dofTypes_u, dofSteps);
    if (dofSteps[0] != dofSteps[1]) throw std::invalid_argument(ModelName+" requires "+ DofNames_u[0] + " and " + DofNames_u[1] + " to be in the same solver step\n");
    Step_u = dofSteps[0];

    dofs->getDofTypesSteps(DofNames_phase, dofType_phase, Step_phase);
    dofs->getDofTypesSteps(DofNames_p, dofTypes_p, Step_p);

    std::string SolidMatName; inputs.GetRequired(SolidMatName, {"Models",MyName,"Solid"});
    std::string FluidMatName; inputs.GetRequired(FluidMatName, {"Models",MyName,"Fluid"});

    inputs.GetRequired(Bulk_s, {"properties",SolidMatName,"Bulk"});
    inputs.GetRequired(Bulk_f, {"properties",FluidMatName,"Bulk"});



    conservative = true;
    inputs.GetOptional(conservative, {"Models",MyName,"conservative"});

    useLumped = false;
    inputs.GetOptional(useLumped,{"Models",MyName,"lumped"});

    useSUPG = false;
    inputs.GetOptional(useSUPG, {"Models",MyName,"supg"});
    if (useSUPG){
        supg = new SUPG(inputs);
    }
}

void MassBalance::Assemble(Mat& K, Vec& f, Constrainer* cons, size_t step){
    if (step == Step_p){
        size_t ipcount = mesh->ElementGroups[ElemGroupIndex_phase].BaseElem->ipcount;
        size_t nNodes_Vel = mesh->ElementGroups[ElemGroupIndex_u].NNodes_per_elem;
        size_t nNodes_Phase = mesh->ElementGroups[ElemGroupIndex_phase].NNodes_per_elem;
        size_t nNodes_Pres = mesh->ElementGroups[ElemGroupIndex_p].NNodes_per_elem;

        std::vector<double> w(ipcount);
        std::vector<Eigen::RowVectorXd> Nv(ipcount); for (size_t ip=0; ip<ipcount;  ip++) Nv[ip].resize(nNodes_Vel); 
        std::vector<Eigen::MatrixXd> Gv(ipcount); for (size_t ip=0; ip<ipcount;  ip++) Gv[ip].resize(2, nNodes_Vel); 
        Eigen::RowVectorXd divGvxvy(2*nNodes_Vel);
        Eigen::MatrixXd Nvxvy(2,2*nNodes_Vel), Gvxy(2,2*nNodes_Vel);
        std::vector<Eigen::RowVectorXd> Nph(ipcount); for (size_t ip=0; ip<ipcount;  ip++) Nph[ip].resize(nNodes_Phase); 
        std::vector<Eigen::MatrixXd> Gph(ipcount); for (size_t ip=0; ip<ipcount;  ip++) Gph[ip].resize(2, nNodes_Phase); 
        std::vector<Eigen::RowVectorXd> Npr(ipcount); for (size_t ip=0; ip<ipcount;  ip++) Npr[ip].resize(nNodes_Pres); 
        std::vector<Eigen::MatrixXd> Gpr(ipcount); for (size_t ip=0; ip<ipcount;  ip++) Gpr[ip].resize(2, nNodes_Pres); 
        std::vector<Eigen::MatrixXd> G2pr(ipcount); for (size_t ip=0; ip<ipcount;  ip++) G2pr[ip].resize(3, nNodes_Pres); 

        Eigen::RowVectorXd Nstab_pr(nNodes_Pres); 
        Eigen::MatrixXd Gstab_pr(2,nNodes_Pres); 

        std::vector<size_t> El_Vel(nNodes_Vel), El_Phase(nNodes_Phase), El_Pres(nNodes_Pres);

        std::vector<PetscInt> dofsU(2*nNodes_Vel), dofsPhase(nNodes_Phase), dofsPres(nNodes_Pres);

        Eigen::VectorXd U(2*nNodes_Vel);
        Eigen::VectorXd Phase(nNodes_Phase), dPhase(nNodes_Phase);
        Eigen::VectorXd Pres(nNodes_Pres), dPres(nNodes_Pres);
        double dXdt = physics->timeScheme->du_dt;
        double supg_scale = 0;
        Eigen::RowVectorXd C_Lumped(nNodes_Pres);

        Eigen::VectorXd F_P(nNodes_Pres);
        Eigen::MatrixXd K_PP(nNodes_Pres, nNodes_Pres);
        Eigen::MatrixXd K_PU(nNodes_Pres, 2*nNodes_Vel);
        Eigen::MatrixXd K_PPh(nNodes_Pres, nNodes_Phase);

        for (size_t el = 0; el < mesh->ElementGroups[ElemGroupIndex_p].NElems; el++){
            mesh->getShapeGrads(ElemGroupIndex_u, el, El_Vel, Nv, Gv, w);
            mesh->getShapeGrads(ElemGroupIndex_p, el, El_Pres, Npr, Gpr, G2pr, w);
            mesh->getShapeGrads(ElemGroupIndex_phase, el, El_Phase, Nph, Gph, w);

            if (useSUPG){
                supg_scale = supg->getScale(w);
            }

            dofs->getDofForNodes(El_Vel, dofTypes_u, dofsU);
            dofs->getDofForNodes(El_Phase, dofType_phase, dofsPhase);
            dofs->getDofForNodes(El_Pres, dofTypes_p, dofsPres);

            physics->StateVectors[Step_u].GetValues(dofsU, U);
            physics->StateVectors[Step_phase].GetValues(dofsPhase, Phase);
            physics->dStateVectors[Step_phase].GetValues(dofsPhase, dPhase);
            physics->StateVectors[Step_p].GetValues(dofsPres, Pres);
            physics->dStateVectors[Step_p].GetValues(dofsPres, dPres);

            F_P.setZero();   
            K_PP.setZero();  
            K_PU.setZero();  
            K_PPh.setZero(); 

            C_Lumped.setZero();
            for (size_t ip = 0; ip < ipcount; ip++){
                double phi = Nph[ip]*Phase; phi = std::max(0.0,std::min(1.0,phi));

                //special matrices
                divGvxvy(Eigen::seq(0,nNodes_Vel-1)) = Gv[ip](0,Eigen::indexing::all); divGvxvy(Eigen::seq(nNodes_Vel, 2*nNodes_Vel-1)) = Gv[ip](1,Eigen::indexing::all);
                Nvxvy.setZero(); Nvxvy(0,Eigen::seq(0,nNodes_Vel-1)) = Nv[ip]; Nvxvy(1,Eigen::seq(nNodes_Vel,2*nNodes_Vel-1)) = Nv[ip];
                Gvxy.setZero(); Gvxy(0,Eigen::seq(0,nNodes_Vel-1)) = Gv[ip](0,Eigen::indexing::all); Gvxy(1,Eigen::seq(nNodes_Vel,2*nNodes_Vel-1)) = Gv[ip](1,Eigen::indexing::all);

                if (useSUPG){
                    supg->GetStabilised(Npr[ip], Gpr[ip], G2pr[ip], Nv[ip], Gv[ip], U, supg_scale, 0, Nstab_pr, Gstab_pr);
                } else {
                    Nstab_pr = Npr[ip]; 
                    Gstab_pr=Gpr[ip];
                }

                //compressibility terms
                if (useLumped==false){
                    F_P += w[ip]/Bulk_s*Nstab_pr.transpose()*phi*(Npr[ip]*dPres);
                    K_PP += w[ip]/Bulk_s*Nstab_pr.transpose()*phi*Npr[ip]*dXdt; 
                    K_PPh += w[ip]/Bulk_s*Nstab_pr.transpose()*Nph[ip]*(Npr[ip]*dPres);

                    F_P += w[ip]/Bulk_f*Nstab_pr.transpose()*(1.0-phi)*(Npr[ip]*dPres);
                    K_PP += w[ip]/Bulk_f*Nstab_pr.transpose()*(1.0-phi)*Npr[ip]*dXdt; 
                    K_PPh += w[ip]/Bulk_f*Nstab_pr.transpose()*-1.0*Nph[ip]*(Npr[ip]*dPres);
                } else {
                    C_Lumped += w[ip]*Npr[ip].transpose()*(1.0/Bulk_s*phi+1.0/Bulk_f*(1-phi));
                }

                //change in phasefield
        //        F_P += w[ip]*Nstab_pr.transpose()*Nph[ip]*dPhase;
        //        K_PPh += w[ip]*Nstab_pr.transpose()*Nph[ip]*dXdt;

        //        F_P += - w[ip]*Nstab_pr.transpose()*Nph[ip]*dPhase;
        //        K_PPh += - w[ip]*Nstab_pr.transpose()*Nph[ip]*dXdt;

                //divergence terms
                if (conservative == false){ //non mass conserving
                    F_P += w[ip]*Nstab_pr.transpose()*(Nph[ip]*Phase)*(divGvxvy*U) + w[ip]*Npr[ip].transpose()*U.transpose()*Nvxvy.transpose()*Gph[ip]*Phase;
                    K_PPh += w[ip]*Nstab_pr.transpose()*Nph[ip]*(divGvxvy*U) + w[ip]*Npr[ip].transpose()*U.transpose()*Nvxvy.transpose()*Gph[ip];
                    K_PU += w[ip]*Nstab_pr.transpose()*(Nph[ip]*Phase)*divGvxvy + w[ip]*Npr[ip].transpose()*Phase.transpose()*Gph[ip].transpose()*Nvxvy;

                    F_P += w[ip]*Nstab_pr.transpose()*(1.0-(Nph[ip]*Phase))*(divGvxvy*U) - w[ip]*Npr[ip].transpose()*U.transpose()*Nvxvy.transpose()*Gph[ip]*Phase;
                    K_PPh += -w[ip]*Nstab_pr.transpose()*Nph[ip]*(divGvxvy*U) - w[ip]*Npr[ip].transpose()*U.transpose()*Nvxvy.transpose()*Gph[ip];
                    K_PU += w[ip]*Nstab_pr.transpose()*(1.0-(Nph[ip]*Phase))*divGvxvy - w[ip]*Npr[ip].transpose()*Phase.transpose()*Gph[ip].transpose()*Nvxvy;
                } else { //mass conserving
                    F_P -= w[ip] * Gstab_pr.transpose()*(Nvxvy*U)*phi;
                    K_PPh -= w[ip] * Gstab_pr.transpose()*(Nvxvy*U)*Nph[ip];
                    K_PU -= w[ip] * Gstab_pr.transpose()*Nvxvy*phi;

                    F_P -= w[ip] * Gstab_pr.transpose()*(Nvxvy*U)*(1.0-phi);
                    K_PPh -= -w[ip] * Gstab_pr.transpose()*(Nvxvy*U)*Nph[ip];
                    K_PU -= w[ip] * Gstab_pr.transpose()*Nvxvy*(1.0-phi);
                }

                //compressibility-divergence correction
                if (conservative == false) {  //non-conservative
                    F_P += w[ip]/Bulk_s*Nstab_pr.transpose()*phi*U.transpose()*Nvxvy.transpose()*Gpr[ip]*Pres;
                    K_PP += w[ip]/Bulk_s*Nstab_pr.transpose()*phi*U.transpose()*Nvxvy.transpose()*Gpr[ip];
                    K_PPh += w[ip]/Bulk_s*Nstab_pr.transpose()*U.transpose()*Nvxvy.transpose()*Gpr[ip]*Pres*Nph[ip];
                    K_PU += w[ip]/Bulk_s*Nstab_pr.transpose()*phi*Pres.transpose()*Gpr[ip].transpose()*Nvxvy;

                    F_P += w[ip]/Bulk_f*Nstab_pr.transpose()*(1.0-phi)*U.transpose()*Nvxvy.transpose()*Gpr[ip]*Pres;
                    K_PP += w[ip]/Bulk_f*Nstab_pr.transpose()*(1.0-phi)*U.transpose()*Nvxvy.transpose()*Gpr[ip];
                    K_PPh += -w[ip]/Bulk_f*Nstab_pr.transpose()*U.transpose()*Nvxvy.transpose()*Gpr[ip]*Pres*Nph[ip];
                    K_PU += w[ip]/Bulk_f*Nstab_pr.transpose()*(1.0-phi)*Pres.transpose()*Gpr[ip].transpose()*Nvxvy;
                } else { //conservative
                    F_P -= w[ip]/Bulk_s*Gstab_pr.transpose()*phi*(Nvxvy*U)*(Npr[ip]*Pres);
                    K_PP -= w[ip]/Bulk_s*Gstab_pr.transpose()*phi*(Nvxvy*U)*Npr[ip];
                    K_PPh -= w[ip]/Bulk_s*Gstab_pr.transpose()*(Nvxvy*U)*(Npr[ip]*Pres)*Nph[ip];
                    K_PU -= w[ip]/Bulk_s*Gstab_pr.transpose()*phi*Nvxvy*(Npr[ip]*Pres);

                    F_P -= w[ip]/Bulk_f*Gstab_pr.transpose()*(1.0-phi)*(Nvxvy*U)*(Npr[ip]*Pres);
                    K_PP -= w[ip]/Bulk_f*Gstab_pr.transpose()*(1.0-phi)*(Nvxvy*U)*Npr[ip];
                    K_PPh -= w[ip]/Bulk_f*Gstab_pr.transpose()*-1.0*(Nvxvy*U)*(Npr[ip]*Pres)*Nph[ip];
                    K_PU -= w[ip]/Bulk_f*Gstab_pr.transpose()*(1.0-phi)*Nvxvy*(Npr[ip]*Pres);
                }
            }

            if (useLumped){
                for (size_t i = 0; i < nNodes_Pres; i++){
                    F_P(i)      +=  C_Lumped(i)*dPres(i);
                    K_PP(i,i)   +=  C_Lumped(i)*dXdt; 
                }
            }

            VecAdd(f, dofsPres, F_P);
            MatAdd(K, dofsPres, dofsPres, K_PP);
            if (step == Step_u){
                MatAdd(K, dofsPres, dofsU, K_PU);
            }
            if (step == Step_phase){
                MatAdd(K, dofsPres, dofsPhase, K_PPh);
            }
        }
    }
}