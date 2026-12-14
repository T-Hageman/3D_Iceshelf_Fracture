#include "ConstitutiveViscoElastic.h"
#include "../../../Physics/physics.h"

void Register_TwoPhaseViscoElastic(){
    ModelNames.push_back("Eulerian/ConstitutiveViscoElastic");
    ModelCreators.push_back(New_TwoPhaseViscoElastic);
}
BaseModel* New_TwoPhaseViscoElastic(Physics& My_Physics, std::string MyNameIn){
    return new ConstitutiveViscoElastic(My_Physics, MyNameIn);
}

ConstitutiveViscoElastic::ConstitutiveViscoElastic(Physics& My_Physics, std::string MyName): BaseModel(My_Physics, MyName){
    ModelName = "Eulerian/ConstitutiveViscoElastic";
}

ConstitutiveViscoElastic::~ConstitutiveViscoElastic(){
    delete supg;
}

void ConstitutiveViscoElastic::init(inputData& inputs){
    Setup(inputs);

    std::vector<size_t> UniqueNodes_u = mesh->ElementGroups[ElemGroupIndex_u].GetUniqueNodes();
    dofs->AddDofs(UniqueNodes_u, dofTypes_u);

    std::vector<size_t> UniqueNodes_pres = mesh->ElementGroups[ElemGroupIndex_p].GetUniqueNodes();
    dofs->AddDofs(UniqueNodes_pres, dofType_p);

    std::vector<size_t> UniqueNodes_phase = mesh->ElementGroups[ElemGroupIndex_phase].GetUniqueNodes();
    dofs->AddDofs(UniqueNodes_phase, dofType_phase);

    std::vector<size_t> UniqueNodes_stress = mesh->ElementGroups[ElemGroupIndex_stress].GetUniqueNodes();
    dofs->AddDofs(UniqueNodes_stress, dofTypes_stress);
}

void ConstitutiveViscoElastic::load(inputData& inputs, SaveDataFile& data){
    Setup(inputs);
}

void ConstitutiveViscoElastic::save(SaveDataFile& data){

}

void ConstitutiveViscoElastic::Setup(inputData& inputs){
    std::string EGroupName_ph, EGroupName_u, EGroupName_s, EGroupName_p;
    inputs.GetRequired(EGroupName_ph, {"Models",MyName,"ElementGroup_phase"});
    inputs.GetRequired(EGroupName_u, {"Models",MyName,"ElementGroup_vel"});
    inputs.GetRequired(EGroupName_s, {"Models",MyName,"ElementGroup_stress"});
    inputs.GetRequired(EGroupName_p, {"Models",MyName,"ElementGroup_p"});

    ElemGroupIndex_u = mesh->GetElementGroupIdx(EGroupName_u);
    ElemGroupIndex_stress = mesh->GetElementGroupIdx(EGroupName_s);
    ElemGroupIndex_p = mesh->GetElementGroupIdx(EGroupName_p);
    ElemGroupIndex_phase = mesh->GetElementGroupIdx(EGroupName_ph);

    std::vector<size_t> dofSteps;
    dofs->getDofTypesSteps(DofNames_u, dofTypes_u, dofSteps);
    if (dofSteps[0] != dofSteps[1]) throw std::invalid_argument(ModelName+" requires "+ DofNames_u[0] + " and " + DofNames_u[1] + " to be in the same solver step\n");
    Step_u = dofSteps[0];

    dofs->getDofTypesSteps(DofNames_p, dofType_p, Step_p);
    dofs->getDofTypesSteps(DofNames_phase, dofType_phase, Step_phase);

    dofs->getDofTypesSteps(DofNames_stress, dofTypes_stress, dofSteps);
    if (dofSteps[0] != dofSteps[1]) throw std::invalid_argument(ModelName+" requires "+ DofNames_stress[0] +", "+ DofNames_stress[1]+", "+ DofNames_stress[2]+ " and " + DofNames_stress[3] + " to be in the same solver step\n");
    Step_s = dofSteps[0];

    std::string SolidMatName; inputs.GetRequired(SolidMatName, {"Models",MyName,"Material"});
    inputs.GetRequired(Shear,{"properties",SolidMatName,"Shear"});
    inputs.GetRequired(Bulk,{"properties",SolidMatName,"Bulk"});
    inputs.GetRequired(A,{"properties",SolidMatName,"A"});
    inputs.GetRequired(n,{"properties",SolidMatName,"n"});
    Lame = Bulk - 2.0/3.0*Shear;

    iVec(0) = 1.0; iVec(1) = 1.0; iVec(2) = 1.0; iVec(3)=0.0;

    DShear.setZero();
    DShear(0,0) = 4.0/3.0*Shear; DShear(1,1) = 4.0/3.0*Shear; DShear(2,2) = 4.0/3.0*Shear; DShear(3,3) = Shear;
    DShear(1,0) = -2.0/3.0*Shear; DShear(2,0) = -2.0/3.0*Shear;
    DShear(0,1) = -2.0/3.0*Shear; DShear(2,1) = -2.0/3.0*Shear;
    DShear(0,2) = -2.0/3.0*Shear; DShear(1,2) = -2.0/3.0*Shear;

    DTotal.setZero();
    DTotal(0,0) = Lame+2*Shear; DTotal(1,1) = Lame+2*Shear; DTotal(2,2) = Lame+2*Shear; DTotal(3,3) = Shear;
    DTotal(1,0) = Lame; DTotal(2,0) = Lame;
    DTotal(0,1) = Lame; DTotal(2,1) = Lame;
    DTotal(0,2) = Lame; DTotal(1,2) = Lame;

    P.setZero();
    P(0,0)=2.0/3.0; P(1,1)=2.0/3.0; P(2,2) = 2.0/3.0; P(3,3)=1.0;
    P(1,0)=-1.0/3.0; P(2,0)=-1.0/3.0; 
    P(0,1)=-1.0/3.0; P(2,1)=-1.0/3.0; 
    P(0,2)=-1.0/3.0; P(1,2)=-1.0/3.0;

    conservative = true;
    inputs.GetOptional(conservative, {"Models",MyName,"conservative"});

    useSUPG = false;
    inputs.GetOptional(conservative, {"Models",MyName,"supg"});
    if (useSUPG){
        supg = new SUPG(inputs);
    }
}

void ConstitutiveViscoElastic::Assemble(Mat& K, Vec& f, Constrainer* cons, size_t step){
    if (step == Step_s){
        size_t ipcount = mesh->ElementGroups[ElemGroupIndex_p].BaseElem->ipcount;
        size_t nNodes_Vel = mesh->ElementGroups[ElemGroupIndex_u].NNodes_per_elem;
        size_t nNodes_Stress = mesh->ElementGroups[ElemGroupIndex_stress].NNodes_per_elem;
        size_t nNodes_Pres = mesh->ElementGroups[ElemGroupIndex_p].NNodes_per_elem;
        size_t nNodes_Phase = mesh->ElementGroups[ElemGroupIndex_phase].NNodes_per_elem;

        std::vector<double> w(ipcount);

        std::vector<Eigen::RowVectorXd> Nv(ipcount); for (size_t ip=0; ip<ipcount;  ip++) Nv[ip].resize(nNodes_Vel); 
        std::vector<Eigen::MatrixXd> Gv(ipcount); for (size_t ip=0; ip<ipcount;  ip++) Gv[ip].resize(2, nNodes_Vel); 
        Eigen::RowVectorXd divGvxvy(2*nNodes_Vel);
        Eigen::MatrixXd Nvxvy(2,2*nNodes_Vel);
        Eigen::MatrixXd B(4, 2*nNodes_Vel);

        std::vector<Eigen::RowVectorXd> Npr(ipcount); for (size_t ip=0; ip<ipcount;  ip++) Npr[ip].resize(nNodes_Pres); 
        std::vector<Eigen::MatrixXd> Gpr(ipcount); for (size_t ip=0; ip<ipcount;  ip++) Gpr[ip].resize(2, nNodes_Pres); 

        std::vector<Eigen::RowVectorXd> Nph(ipcount); for (size_t ip=0; ip<ipcount;  ip++) Nph[ip].resize(nNodes_Phase); 
        std::vector<Eigen::MatrixXd> Gph(ipcount); for (size_t ip=0; ip<ipcount;  ip++) Gph[ip].resize(2, nNodes_Phase); 

        std::vector<Eigen::RowVectorXd> Nstr(ipcount); for (size_t ip=0; ip<ipcount;  ip++) Nstr[ip].resize(nNodes_Stress); 
        std::vector<Eigen::MatrixXd> Gstr(ipcount); for (size_t ip=0; ip<ipcount;  ip++) Gstr[ip].resize(2, nNodes_Stress); 
        std::vector<Eigen::MatrixXd> G2str(ipcount); for (size_t ip=0; ip<ipcount;  ip++) G2str[ip].resize(3, nNodes_Stress); 
        Eigen::MatrixXd Nstresscomps(4,4*nNodes_Stress);
        Eigen::MatrixXd NstresscompsStab(4,4*nNodes_Stress);

        Eigen::RowVectorXd Nstab_str(nNodes_Stress);
        Eigen::MatrixXd Gstab_str(2,nNodes_Stress);
        Eigen::RowVectorXd C_Lumped(nNodes_Stress);

        std::vector<size_t> El_Vel(nNodes_Vel), El_Stress(nNodes_Stress), El_Pres(nNodes_Pres), El_Phase(nNodes_Phase);

        std::vector<PetscInt> dofsU(2*nNodes_Vel), dofsStress(4*nNodes_Stress), dofsPS(nNodes_Pres), dofsPhase(nNodes_Phase);

        Eigen::VectorXd U(2*nNodes_Vel), dU(2*nNodes_Vel);
        Eigen::VectorXd Stress(4*nNodes_Stress), dStress(4*nNodes_Stress);
        Eigen::VectorXd PS(nNodes_Pres), dPS(nNodes_Pres);
        Eigen::VectorXd PHASE(nNodes_Phase);

        double dXdt = physics->timeScheme->du_dt;
        double supg_scale = 0;

        Eigen::VectorXd F_Stress(4*nNodes_Stress);
        Eigen::MatrixXd K_SS(4*nNodes_Stress, 4*nNodes_Stress);
        Eigen::MatrixXd K_SU(4*nNodes_Stress, 2*nNodes_Vel);
        Eigen::MatrixXd K_SP(4*nNodes_Stress, nNodes_Pres);
        Eigen::MatrixXd K_SPH(4*nNodes_Stress, nNodes_Phase);

        for (size_t el = 0; el < mesh->ElementGroups[ElemGroupIndex_stress].NElems; el++){
            mesh->getShapeGrads(ElemGroupIndex_u, el, El_Vel, Nv, Gv, w);
            mesh->getShapeGrads(ElemGroupIndex_stress, el, El_Stress, Nstr, Gstr, G2str, w);
            mesh->getShapeGrads(ElemGroupIndex_p, el, El_Pres, Npr, Gpr, w);
            mesh->getShapeGrads(ElemGroupIndex_phase, el, El_Phase, Nph, Gph, w);
            if (useSUPG){
                supg_scale = supg->getScale(w);
            }

            dofs->getDofForNodes(El_Vel, dofTypes_u, dofsU);
            dofs->getDofForNodes(El_Stress, dofTypes_stress, dofsStress);
            dofs->getDofForNodes(El_Pres, dofType_p, dofsPS);
            dofs->getDofForNodes(El_Phase, dofType_phase, dofsPhase);

            physics->StateVectors[Step_u].GetValues(dofsU, U);
            physics->dStateVectors[Step_u].GetValues(dofsU, dU);
            physics->StateVectors[Step_s].GetValues(dofsStress, Stress);
            physics->dStateVectors[Step_s].GetValues(dofsStress, dStress);
            physics->StateVectors[Step_p].GetValues(dofsPS, PS);
            physics->dStateVectors[Step_p].GetValues(dofsPS, dPS);
            physics->StateVectors[Step_phase].GetValues(dofsPhase, PHASE);

            F_Stress.setZero();
            K_SS.setZero();
            K_SU.setZero();
            K_SP.setZero();
            K_SPH.setZero();

            C_Lumped.setZero();
            for (size_t ip = 0; ip < ipcount; ip++){
                double phi = Nph[ip]*PHASE; phi = std::max(0.0,std::min(1.0,phi));

                //special matrices
                if (useSUPG){
                    supg->GetStabilised(Nstr[ip], Gstr[ip], G2str[ip], Nv[ip], Gv[ip], U, supg_scale, 0.0, Nstab_str, Gstab_str);
                } else {
                    Nstab_str = Nstr[ip];
                    Gstab_str = Gstr[ip];
                }

                divGvxvy(Eigen::seq(0,nNodes_Vel-1)) = Gv[ip](0,Eigen::indexing::all); divGvxvy(Eigen::seq(nNodes_Vel, 2*nNodes_Vel-1)) = Gv[ip](1,Eigen::indexing::all);
                Nvxvy.setZero(); Nvxvy(0,Eigen::seq(0,nNodes_Vel-1)) = Nv[ip]; Nvxvy(1,Eigen::seq(nNodes_Vel,2*nNodes_Vel-1)) = Nv[ip];
                Nstresscomps.setZero(); NstresscompsStab.setZero();
                for (size_t i = 0; i < 4; i++){
                    Nstresscomps(i,Eigen::seq(i*nNodes_Stress, (i+1)*nNodes_Stress-1)) = Nstr[ip];
                    NstresscompsStab(i,Eigen::seq(i*nNodes_Stress, (i+1)*nNodes_Stress-1)) = Nstab_str;
                }
                B.setZero();
                B(0,Eigen::seq(0,nNodes_Vel-1)) = Gv[ip](0, Eigen::indexing::all); B(3,Eigen::seq(0,nNodes_Vel-1)) = Gv[ip](1, Eigen::indexing::all);
                B(1,Eigen::seq(nNodes_Vel,2*nNodes_Vel-1)) = Gv[ip](1, Eigen::indexing::all); B(3,Eigen::seq(nNodes_Vel,2*nNodes_Vel-1)) = Gv[ip](0, Eigen::indexing::all);

                //time variation term
                //F_Stress += w[ip]*NstresscompsStab.transpose()*Nstresscomps*dStress;
                //K_SS += w[ip]*NstresscompsStab.transpose()*Nstresscomps*dXdt;
                C_Lumped += w[ip]*Nstr[ip];

                //advection term
                /*
                for (size_t i = 0; i < 4; i++){
                    if (conservative == false){ //non-conservative form
                        F_Stress(Eigen::seq(i*nNodes_Stress, (i+1)*nNodes_Stress-1)) 
                                += w[ip]*Nstab_str.transpose()*U.transpose()*Nvxvy.transpose()*Gstr[ip]*Stress(Eigen::seq(i*nNodes_Stress, (i+1)*nNodes_Stress-1))
                                +  w[ip]*Nstab_str.transpose()*Nstr[ip]*Stress(Eigen::seq(i*nNodes_Stress, (i+1)*nNodes_Stress-1))*divGvxvy*U;

                        K_SS(Eigen::seq(i*nNodes_Stress, (i+1)*nNodes_Stress-1),Eigen::seq(i*nNodes_Stress, (i+1)*nNodes_Stress-1))
                                += w[ip]*Nstab_str.transpose()*U.transpose()*Nvxvy.transpose()*Gstr[ip]
                                +  w[ip]*Nstab_str.transpose()*divGvxvy*U*Nstr[ip];

                        K_SU(Eigen::seq(i*nNodes_Stress, (i+1)*nNodes_Stress-1),Eigen::indexing::all)
                            += w[ip]*Nstab_str.transpose()*Stress(Eigen::seq(i*nNodes_Stress, (i+1)*nNodes_Stress-1)).transpose()*Gstr[ip].transpose()*Nvxvy
                            +  w[ip]*Nstab_str.transpose()*Nstr[ip]*Stress(Eigen::seq(i*nNodes_Stress, (i+1)*nNodes_Stress-1))*divGvxvy;
                    } else { //conservative form
                        F_Stress(Eigen::seq(i*nNodes_Stress, (i+1)*nNodes_Stress-1)) 
                                += -w[ip]*Gstab_str.transpose()*(Nvxvy*U)*(Nstr[ip]*Stress(Eigen::seq(i*nNodes_Stress, (i+1)*nNodes_Stress-1)));

                        K_SS(Eigen::seq(i*nNodes_Stress, (i+1)*nNodes_Stress-1),Eigen::seq(i*nNodes_Stress, (i+1)*nNodes_Stress-1))
                                += - w[ip]*Gstab_str.transpose()*(Nvxvy*U)*Nstr[ip];

                        K_SU(Eigen::seq(i*nNodes_Stress, (i+1)*nNodes_Stress-1),Eigen::indexing::all)
                                += - w[ip]*Gstab_str.transpose()*(Nstr[ip]*Stress(Eigen::seq(i*nNodes_Stress, (i+1)*nNodes_Stress-1)))*Nvxvy;
                    }
                }
                */

                if (false){
                    //source terms, pressure   
                    F_Stress += w[ip]*NstresscompsStab.transpose()*iVec*Npr[ip]*dPS*phi;
                    K_SP += w[ip]*NstresscompsStab.transpose()*iVec*Npr[ip]*dXdt*phi;
                    K_SPH += w[ip]*NstresscompsStab.transpose()*iVec*(Npr[ip]*dPS)*Nph[ip];

                    //source terms, shear
                    F_Stress += -w[ip]*NstresscompsStab.transpose()*DShear*B*U*phi;
                    K_SU += -w[ip]*NstresscompsStab.transpose()*DShear*B*phi;
                    K_SPH += -w[ip]*NstresscompsStab.transpose()*DShear*B*U*Nph[ip];
                } else {
                    //shear only
                    F_Stress += -w[ip]*NstresscompsStab.transpose()*DShear*B*U*phi;
                    K_SU += -w[ip]*NstresscompsStab.transpose()*DShear*B*phi;
                }

                //sink term, visco-elasticity
                Eigen::Vector4d Dev_stress = P*Nstresscomps*Stress;
                F_Stress += w[ip]*NstresscompsStab.transpose()*DTotal*A  *std::pow(Dev_stress.transpose()*Dev_stress, (n-1.0)/2.0)*Dev_stress;
                K_SS     += w[ip]*NstresscompsStab.transpose()*DTotal*A*n*std::pow(Dev_stress.transpose()*Dev_stress, (n-1.0)/2.0)*P*Nstresscomps;

            }
            for (size_t i = 0; i < nNodes_Stress; i++){
                Nstresscomps.setZero();
                for (size_t j = 0; j < 4; j++){
                    Nstresscomps(j,j*nNodes_Stress+i) = 1.0;
                }
                F_Stress += C_Lumped(i)*Nstresscomps.transpose()*Nstresscomps*dStress;
                K_SS += C_Lumped(i)*Nstresscomps.transpose()*Nstresscomps*dXdt;

            //    Eigen::Vector4d Dev_stress = P*Nstresscomps*Stress;
            //    F_Stress += C_Lumped(i)*NstresscompsStab.transpose()*DTotal*A  *std::pow(Dev_stress.transpose()*Dev_stress, (n-1.0)/2.0)*Dev_stress;
            //    K_SS     += C_Lumped(i)*NstresscompsStab.transpose()*DTotal*A*n*std::pow(Dev_stress.transpose()*Dev_stress, (n-1.0)/2.0)*P*Nstresscomps;
            }
            


            VecAdd(f, dofsStress, F_Stress);
            MatAdd(K, dofsStress, dofsStress, K_SS);
            if (step == Step_u) MatAdd(K, dofsStress, dofsU, K_SU);
            if (step == Step_p) MatAdd(K, dofsStress, dofsPS, K_SP);
            if (step == Step_phase) MatAdd(K, dofsStress, dofsPhase, K_SPH);
        }
    }
}