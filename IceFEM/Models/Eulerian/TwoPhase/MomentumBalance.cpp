
#include "MomentumBalance.h"
#include "../../../Physics/physics.h"

void Register_TwoPhaseMomentum(){
    ModelNames.push_back("Eulerian/MomentumBalance");
    ModelCreators.push_back(New_TwoPhaseMomentum);
}
BaseModel* New_TwoPhaseMomentum(Physics& My_Physics, std::string MyNameIn){
    return new MomentumBalance(My_Physics, MyNameIn);
}

MomentumBalance::MomentumBalance(Physics& My_Physics, std::string MyName): BaseModel(My_Physics, MyName){
    ModelName = "Eulerian/MomentumBalance";
}

MomentumBalance::~MomentumBalance(){
    delete supg;
}

void MomentumBalance::init(inputData& inputs){
    Setup(inputs);

    std::vector<size_t> UniqueNodes_u = mesh->ElementGroups[ElemGroupIndex_u].GetUniqueNodes();
    dofs->AddDofs(UniqueNodes_u, dofTypes_u);

    std::vector<size_t> UniqueNodes_phase = mesh->ElementGroups[ElemGroupIndex_phase].GetUniqueNodes();
    dofs->AddDofs(UniqueNodes_phase, dofType_phase);

    std::vector<size_t> UniqueNodes_pres = mesh->ElementGroups[ElemGroupIndex_p].GetUniqueNodes();
    dofs->AddDofs(UniqueNodes_pres, dofType_pf);

    std::vector<size_t> UniqueNodes_stress = mesh->ElementGroups[ElemGroupIndex_stress].GetUniqueNodes();
    dofs->AddDofs(UniqueNodes_stress, dofTypes_stress);
}

void MomentumBalance::load(inputData& inputs, SaveDataFile& data){
    Setup(inputs);
}

void MomentumBalance::save(SaveDataFile& data){

}

void MomentumBalance::Setup(inputData& inputs){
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

    dofs->getDofTypesSteps(DofNames_phase, dofType_phase, Step_phase);
    dofs->getDofTypesSteps(Dofname_pf, dofType_pf, Step_p);

    dofs->getDofTypesSteps(DofNames_stress, dofTypes_stress, dofSteps);
    if (dofSteps[0] != dofSteps[1]) throw std::invalid_argument(ModelName+" requires "+ DofNames_stress[0] +", "+ DofNames_stress[1]+", "+ DofNames_stress[2]+ " and " + DofNames_stress[3] + " to be in the same solver step\n");
    Step_stress = dofSteps[0];


    std::string SolidMatName; inputs.GetRequired(SolidMatName, {"Models",MyName,"Solid"});
    std::string FluidMatName; inputs.GetRequired(FluidMatName, {"Models",MyName,"Fluid"});

    inputs.GetRequired(rho_s, {"properties",SolidMatName,"Density"});
    inputs.GetRequired(rho_f, {"properties",FluidMatName,"Density"});

    inputs.GetRequired(visc, {"properties",FluidMatName,"Viscosity"});
    inputs.GetRequired(bulk_f, {"properties",FluidMatName,"Bulk"});

    double lame = 0.0-2.0/3.0*visc; lame = 0;
    Df.setZero();
    Df(0,0) = 2.0*visc+lame; Df(1,1) = 2*visc+lame; Df(2,2) = 2*visc+lame; Df(3,3) = visc;
    Df(1,0) = lame; Df(2,0) = lame;
    Df(0,1) = lame; Df(2,1) = lame;
    Df(0,2) = lame; Df(1,2) = lame;

    inputs.GetRequired(conservative,{"Models",MyName,"conservative"});
    inputs.GetRequired(IncludeAdvection,{"Models",MyName,"advection"});
    inputs.GetRequired(useSUPG,{"Models",MyName,"supg"});
    inputs.GetRequired(useLumped,{"Models",MyName,"lumped"});
    inputs.GetRequired(useIsoDiff,{"Models",MyName,"isoDiff"});

    if (useSUPG){
        supg = new SUPG(inputs);
    }
}

void MomentumBalance::Assemble(Mat& K, Vec& f, Constrainer* cons, size_t step){
    if (step == Step_u){
        size_t ipcount = mesh->ElementGroups[ElemGroupIndex_phase].BaseElem->ipcount;
        size_t nNodes_Vel = mesh->ElementGroups[ElemGroupIndex_u].NNodes_per_elem;
        size_t nNodes_Phase = mesh->ElementGroups[ElemGroupIndex_phase].NNodes_per_elem;
        size_t nNodes_Stress = mesh->ElementGroups[ElemGroupIndex_stress].NNodes_per_elem;
        size_t nNodes_Pres = mesh->ElementGroups[ElemGroupIndex_p].NNodes_per_elem;
    
        std::vector<double> w(ipcount);

        std::vector<Eigen::RowVectorXd> Nv(ipcount); for (size_t ip=0; ip<ipcount;  ip++) Nv[ip].resize(nNodes_Vel); 
        std::vector<Eigen::MatrixXd> Gv(ipcount); for (size_t ip=0; ip<ipcount;  ip++) Gv[ip].resize(2, nNodes_Vel); 
        std::vector<Eigen::MatrixXd> G2v(ipcount); for (size_t ip=0; ip<ipcount;  ip++) G2v[ip].resize(3, nNodes_Vel); 
        Eigen::RowVectorXd divGvxvy(2*nNodes_Vel);
        Eigen::MatrixXd Nvxvy(2,2*nNodes_Vel);
        Eigen::MatrixXd B(4, 2*nNodes_Vel);

        Eigen::RowVectorXd Nstab_v(nNodes_Vel);
        Eigen::MatrixXd dNSUPG_dU(nNodes_Vel, 2*nNodes_Vel);
        Eigen::MatrixXd Nstab_vxvy(2,2*nNodes_Vel);
        Eigen::MatrixXd Bstab(4, 2*nNodes_Vel);

        std::vector<Eigen::RowVectorXd> Nph(ipcount); for (size_t ip=0; ip<ipcount;  ip++) Nph[ip].resize(nNodes_Phase); 
        std::vector<Eigen::MatrixXd> Gph(ipcount); for (size_t ip=0; ip<ipcount;  ip++) Gph[ip].resize(2, nNodes_Phase); 

        std::vector<Eigen::RowVectorXd> Npr(ipcount); for (size_t ip=0; ip<ipcount;  ip++) Npr[ip].resize(nNodes_Pres); 
        std::vector<Eigen::MatrixXd> Gpr(ipcount); for (size_t ip=0; ip<ipcount;  ip++) Gpr[ip].resize(2, nNodes_Pres); 

        std::vector<Eigen::RowVectorXd> Nstr(ipcount); for (size_t ip=0; ip<ipcount;  ip++) Nstr[ip].resize(nNodes_Stress); 
        std::vector<Eigen::MatrixXd> Gstr(ipcount); for (size_t ip=0; ip<ipcount;  ip++) Gstr[ip].resize(2, nNodes_Stress); 
        Eigen::MatrixXd Nstresscomps(4,4*nNodes_Stress);

        std::vector<size_t> El_Vel(nNodes_Vel), El_Phase(nNodes_Phase), El_Stress(nNodes_Stress), El_Pres(nNodes_Pres);

        std::vector<PetscInt> dofsU(2*nNodes_Vel), dofsPhase(nNodes_Phase), dofsStress(4*nNodes_Stress), dofsPF(nNodes_Pres);

        Eigen::VectorXd U(2*nNodes_Vel), dU(2*nNodes_Vel), UOld(2*nNodes_Vel);
        Eigen::VectorXd Phase(nNodes_Phase), dPhase(nNodes_Phase), Stress(4*nNodes_Stress), PF(nNodes_Pres);

        Eigen::Vector4d Stress_Fluid, Stress_Solid; 
        Eigen::MatrixXd dStress_Fluid_du(4,2*nNodes_Vel), dStress_Fluid_dpf(4,nNodes_Pres); 
        Eigen::MatrixXd dStress_Solid_dstress(4,4*nNodes_Stress), dStress_Solid_dpf(4,nNodes_Pres);

        Eigen::Vector4d I; I(0) = 1.0; I(1) = 1.0; I(2) = 1.0; I(3) = 0.0;

        Eigen::RowVectorXd C_Lumped(nNodes_Vel);

        double dXdt = physics->timeScheme->du_dt;
        double supg_scale = 0;
        Eigen::Matrix4d Stab_Visc; Stab_Visc = Df;
        Eigen::Matrix4d Df_rho; Df_rho = Df/rho_s;

        Eigen::VectorXd F_U(2*nNodes_Vel);
        Eigen::MatrixXd K_UU(2*nNodes_Vel, 2*nNodes_Vel);
        Eigen::MatrixXd K_UPh(2*nNodes_Vel, nNodes_Phase);
        Eigen::MatrixXd K_UStrss(2*nNodes_Vel, 4*nNodes_Stress);
        Eigen::MatrixXd K_UPf(2*nNodes_Vel, nNodes_Pres);

        for (size_t el = 0; el < mesh->ElementGroups[ElemGroupIndex_u].NElems; el++){
            mesh->getShapeGrads(ElemGroupIndex_u, el, El_Vel, Nv, Gv, G2v, w);
            mesh->getShapeGrads(ElemGroupIndex_stress, el, El_Stress, Nstr, Gstr, w);
            mesh->getShapeGrads(ElemGroupIndex_p, el, El_Pres, Npr, Gpr, w);
            mesh->getShapeGrads(ElemGroupIndex_phase, el, El_Phase, Nph, Gph, w);

            if (useSUPG){
                supg_scale = supg->getScale(w);
            }

            dofs->getDofForNodes(El_Vel, dofTypes_u, dofsU);
            dofs->getDofForNodes(El_Phase, dofType_phase, dofsPhase);
            dofs->getDofForNodes(El_Stress, dofTypes_stress, dofsStress);
            dofs->getDofForNodes(El_Pres, dofType_pf, dofsPF);

            physics->StateVectors[Step_u].GetValues(dofsU, U);
            physics->dStateVectors[Step_u].GetValues(dofsU, dU);
            physics->dStateVectorsOld[Step_u].GetValues(dofsU, UOld);
            physics->StateVectors[Step_phase].GetValues(dofsPhase, Phase);
            physics->dStateVectors[Step_phase].GetValues(dofsPhase, dPhase);
            physics->StateVectors[Step_stress].GetValues(dofsStress, Stress);
            physics->StateVectors[Step_p].GetValues(dofsPF, PF);

            F_U.setZero();
            K_UU.setZero();
            K_UPh.setZero();
            K_UStrss.setZero();
            K_UPf.setZero();

            C_Lumped.setZero();
            for (size_t ip = 0; ip < ipcount; ip++){
                double phi = Nph[ip]*Phase; phi = std::max(0.0,std::min(1.0,phi));
                double rho = rho_s*phi+rho_f*(1-phi);

                if (useIsoDiff){
                    Stab_Visc = GetIsotropicDiffusivity(Nv[ip],U, w, Df, rho);
                }

                //special matrices
                divGvxvy(Eigen::seq(0,nNodes_Vel-1)) = Gv[ip](0,Eigen::indexing::all); divGvxvy(Eigen::seq(nNodes_Vel, 2*nNodes_Vel-1)) = Gv[ip](1,Eigen::indexing::all);
                Nvxvy.setZero(); Nvxvy(0,Eigen::seq(0,nNodes_Vel-1)) = Nv[ip]; Nvxvy(1,Eigen::seq(nNodes_Vel,2*nNodes_Vel-1)) = Nv[ip];
                Nstresscomps.setZero();
                for (size_t i = 0; i < 4; i++){
                    Nstresscomps(i,Eigen::seq(i*nNodes_Stress, (i+1)*nNodes_Stress-1)) = Nstr[ip];
                }
                B.setZero();
                B(0,Eigen::seq(0,nNodes_Vel-1)) = Gv[ip](0, Eigen::indexing::all); B(3,Eigen::seq(0,nNodes_Vel-1)) = Gv[ip](1, Eigen::indexing::all);
                B(1,Eigen::seq(nNodes_Vel,2*nNodes_Vel-1)) = Gv[ip](1, Eigen::indexing::all); B(3,Eigen::seq(nNodes_Vel,2*nNodes_Vel-1)) = Gv[ip](0, Eigen::indexing::all);

                //capacity term (assuming drho_s_dt=0)
                if (useLumped==false){
                    F_U  += w[ip]*Nvxvy.transpose()*rho*Nvxvy*dU;
                    K_UU += w[ip]*Nvxvy.transpose()*rho*Nvxvy*dXdt;
                    K_UPh+= w[ip]*Nvxvy.transpose()*Nvxvy*U*Nph[ip]*(rho_s-rho_f);
                } else {
                    C_Lumped += w[ip]*Nv[ip].transpose()*rho;
                }

                if (IncludeAdvection){
                    if (conservative == false){ //non-conservative form
                        //advection term, part u(divu)
                        F_U   += w[ip]*Nvxvy.transpose()*rho*Nvxvy*U*divGvxvy*U;
                        K_UU  += w[ip]*Nvxvy.transpose()*rho*(Nvxvy*U*divGvxvy+divGvxvy*U*Nvxvy);
                        K_UPh += w[ip]*Nvxvy.transpose()*Nvxvy*U*divGvxvy*U*(rho_s*Nph[ip]-rho_f*Nph[ip]);

                        //advection term, part (ugrad)u
                        for (size_t i = 0; i < 2; i++){
                            F_U(Eigen::seq(i*nNodes_Vel, (i+1)*nNodes_Vel-1)) 
                                    += w[ip]*Nv[ip].transpose()*rho*(U.transpose()*Nvxvy.transpose()*Gv[ip]*U(Eigen::seq(i*nNodes_Vel, (i+1)*nNodes_Vel-1)));

                            K_UU(Eigen::seq(i*nNodes_Vel, (i+1)*nNodes_Vel-1), Eigen::seq(i*nNodes_Vel, (i+1)*nNodes_Vel-1))
                                += w[ip]*Nv[ip].transpose()*rho*(U.transpose()*Nvxvy.transpose()*Gv[ip]);
                            K_UPh(Eigen::seq(i*nNodes_Vel, (i+1)*nNodes_Vel-1),Eigen::indexing::all) 
                                += w[ip]*Nv[ip].transpose()*(rho_s*Nph[ip]-rho_f*Nph[ip])*(U.transpose()*Nvxvy.transpose()*Gv[ip]*U(Eigen::seq(i*nNodes_Vel, (i+1)*nNodes_Vel-1)));
                            K_UU(Eigen::seq(i*nNodes_Vel, (i+1)*nNodes_Vel-1),Eigen::indexing::all)
                                += w[ip]*Nv[ip].transpose()*rho*(U(Eigen::seq(i*nNodes_Vel, (i+1)*nNodes_Vel-1)).transpose()*Gv[ip].transpose()*Nvxvy);
                        }
                    } else {
                        for (size_t i = 0; i < 2; i++){
                            F_U(Eigen::seq(i*nNodes_Vel, (i+1)*nNodes_Vel-1))
                                += -w[ip]*Gv[ip].transpose()*rho*((Nvxvy*U)*(Nv[ip]*U(Eigen::seq(i*nNodes_Vel, (i+1)*nNodes_Vel-1))));

                            K_UU(Eigen::seq(i*nNodes_Vel, (i+1)*nNodes_Vel-1),(Eigen::seq(i*nNodes_Vel, (i+1)*nNodes_Vel-1)))
                                += -w[ip]*Gv[ip].transpose()*rho*((Nvxvy*U)*(Nv[ip]));
                            K_UU(Eigen::seq(i*nNodes_Vel, (i+1)*nNodes_Vel-1),Eigen::indexing::all)
                                += -w[ip]*Gv[ip].transpose()*rho*(Nv[ip]*U(Eigen::seq(i*nNodes_Vel, (i+1)*nNodes_Vel-1)))*Nvxvy;

                            K_UPh(Eigen::seq(i*nNodes_Vel, (i+1)*nNodes_Vel-1),Eigen::indexing::all) 
                                += -w[ip]*Gv[ip].transpose()*((Nvxvy*U)*(Nv[ip]*U(Eigen::seq(i*nNodes_Vel, (i+1)*nNodes_Vel-1))))*(rho_s*Nph[ip]-rho_f*Nph[ip]);
                        }
                    }
                }
                
                //stress divergence contribution of solid
                if (true){
                    Stress_Solid = -I*Npr[ip]*PF + Nstresscomps*Stress;
                    dStress_Solid_dpf = -I*Npr[ip];
                    dStress_Solid_dstress = Nstresscomps;

                    F_U += w[ip]*B.transpose()*phi*Stress_Solid;

                    K_UPf += w[ip]*B.transpose()*phi*dStress_Solid_dpf;
                    K_UStrss  += w[ip]*B.transpose()*phi*dStress_Solid_dstress;
                } else {
                    Stress_Fluid = -I*Npr[ip]*PF + phi*Stab_Visc*(B*U);
                    dStress_Fluid_dpf = -I*Npr[ip];
                    dStress_Fluid_du = phi*Stab_Visc*B;

                    F_U += w[ip]*B.transpose()*phi*Stress_Fluid;
                    K_UPh += w[ip]*B.transpose()*Stress_Fluid*Nph[ip];
                    K_UPf += w[ip]*B.transpose()*phi*dStress_Fluid_dpf;
                    K_UU  += w[ip]*B.transpose()*phi*dStress_Fluid_du;
                }

                //stress divergence contribution of fluid
                Stress_Fluid = -I*Npr[ip]*PF + (1-phi)*Stab_Visc*(B*U);
                dStress_Fluid_dpf = -I*Npr[ip];
                dStress_Fluid_du = (1-phi)*Stab_Visc*B;

                F_U += w[ip]*B.transpose()*(1.0-phi)*Stress_Fluid;
                K_UPh += -w[ip]*B.transpose()*Stress_Fluid*Nph[ip];
                K_UPf += w[ip]*B.transpose()*(1.0-phi)*dStress_Fluid_dpf;
                K_UU  += w[ip]*B.transpose()*(1.0-phi)*dStress_Fluid_du;

                if (useSUPG){
                    double diff = visc;
                    supg->GetStabilised(Nv[ip], Gv[ip], G2v[ip], Nv[ip], Gv[ip], U, supg_scale, diff/rho, Nstab_v, dNSUPG_dU);
                    Nstab_vxvy.setZero(); Nstab_vxvy(0,Eigen::seq(0,nNodes_Vel-1)) = Nstab_v; Nstab_vxvy(1,Eigen::seq(nNodes_Vel,2*nNodes_Vel-1)) = Nstab_v;

                    Eigen::Vector2d res = rho*(Nvxvy*dU+Nvxvy*U*divGvxvy*U);
                    Eigen::MatrixXd dres_dU(2,2*nNodes_Vel); dres_dU.setZero();
                    dres_dU += rho*(Nvxvy*dXdt+Nvxvy*U*divGvxvy+divGvxvy*U*Nvxvy);

                    for (size_t i = 0; i < 2; i++){
                        double ToAdd;
                        ToAdd = (U.transpose()*Nvxvy.transpose()*Gv[ip]*U(Eigen::seq(i*nNodes_Vel, (i+1)*nNodes_Vel-1)));
                        res(i) += rho*ToAdd;
                        dres_dU(i,Eigen::seq(i*nNodes_Vel, (i+1)*nNodes_Vel-1)) += rho*(U.transpose()*Nvxvy.transpose()*Gv[ip]);
                        dres_dU(i,Eigen::indexing::all) += rho*(U(Eigen::seq(i*nNodes_Vel, (i+1)*nNodes_Vel-1)).transpose()*Gv[ip].transpose()*Nvxvy);
                    }

                    F_U  += w[ip]*Nstab_vxvy.transpose()*res;
                    K_UU += w[ip]*Nstab_vxvy.transpose()*dres_dU;

                    K_UU(Eigen::seq(0,nNodes_Vel-1),Eigen::indexing::all)            += w[ip]*dNSUPG_dU.transpose()*res(0);
                    K_UU(Eigen::seq(nNodes_Vel,2*nNodes_Vel-1),Eigen::indexing::all) += w[ip]*dNSUPG_dU.transpose()*res(1);
                }
            }

            if (useLumped){
                for (size_t n = 0; n < nNodes_Vel; n++){
                    Nvxvy.setZero(); Nvxvy(0, n) = 1.0; Nvxvy(1, n+nNodes_Vel) = 1.0;

                    F_U  += C_Lumped(n)*Nvxvy.transpose()*Nvxvy*dU;
                    K_UU += C_Lumped(n)*Nvxvy.transpose()*Nvxvy*dXdt;
                }
            }
            
            VecAdd(f, dofsU, F_U);
            MatAdd(K, dofsU, dofsU, K_UU);
            if (step == Step_phase) MatAdd(K, dofsU, dofsPhase, K_UPh);
            if (step == Step_stress) MatAdd(K, dofsU, dofsStress, K_UStrss);
            if (step == Step_p) MatAdd(K, dofsU, dofsPF, K_UPf);
        }
    }
}