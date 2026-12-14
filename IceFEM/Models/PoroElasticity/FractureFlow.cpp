#include "FractureFlow.h"
#include "../../Physics/physics.h"

/// @brief Registers the model into the model creator
void Register_FractureFlow(){
    ModelNames.push_back("PoroElasticity/FractureFlow");
    ModelCreators.push_back(New_FractureFlow);
}

/// @brief Creates a new phasefield model
/// @param My_Physics input: physics object
/// @param MyNameIn input: name of this model, from where to use input properties
/// @return pointer to the newly created model
BaseModel* New_FractureFlow(Physics& My_Physics, std::string MyNameIn){
    return new FractureFlow(My_Physics, MyNameIn);
}

/// @brief Initializer, forwards to baseModel
/// @param My_Physics //input: physics object, reference copied into model
/// @param MyName   //name of this model, from where to use input properties
FractureFlow::FractureFlow(Physics& My_Physics, std::string MyName): BaseModel(My_Physics, MyName){
    ModelName = "PoroElasticity/FractureFlow";
}

FractureFlow::~FractureFlow(){

}


/// @brief Initialize this model from scratch
/// @param inputs input: JSON object representing the input file
void FractureFlow::init(inputData& inputs){
    Setup(inputs);

   std::vector<size_t> UniqueNodes_u = mesh->ElementGroups[ElemGroupIndex_u].GetUniqueNodes();
   dofs->AddDofs(UniqueNodes_u, dofTypes_u);

   std::vector<size_t> UniqueNodes_p = mesh->ElementGroups[ElemGroupIndex_p].GetUniqueNodes();
   dofs->AddDofs(UniqueNodes_p, dofType_p);

   std::vector<size_t> UniqueNodes_phase = mesh->ElementGroups[ElemGroupIndex_Phase].GetUniqueNodes();
   dofs->AddDofs(UniqueNodes_phase, dofType_phase);

}

/// @brief Loads model from a previous restart savefile
/// @param inputs input: JSON object representing the input file
/// @param data  input: restart data from where to load variables
void FractureFlow::load(inputData& inputs, SaveDataFile& data){
    Setup(inputs);
}

/// @brief Save model to a restart file
/// @param data input: pointer to object in which to save restart data
void FractureFlow::save(SaveDataFile& data){

}

/// @brief Performs set-up of this model based on input file
/// @param inputs input: Input json data file
void FractureFlow::Setup(inputData& inputs){
    //get indices for relevant element groups
    std::string ElemGroupName;
    inputs.GetRequired(ElemGroupName, {"Models", MyName, "ElementGroup_p"});
    ElemGroupIndex_p = mesh->GetElementGroupIdx(ElemGroupName);

    inputs.GetRequired(ElemGroupName, {"Models", MyName, "ElementGroup_phase"});
    ElemGroupIndex_Phase = mesh->GetElementGroupIdx(ElemGroupName);

    inputs.GetRequired(ElemGroupName, {"Models", MyName, "ElementGroup_u"});
    ElemGroupIndex_u = mesh->GetElementGroupIdx(ElemGroupName);

    //get relevant degree of freedmo steps and indices
    std::vector<size_t> dofSteps;
    dofs->getDofTypesSteps(DofNames_u, dofTypes_u, dofSteps);
    if (dofSteps[0] != dofSteps[1]) throw std::invalid_argument(ModelName+" requires "+ DofNames_u[0] + " and " + DofNames_u[1] + " to be in the same solver step\n");
    Step_u = dofSteps[0];

    dofs->getDofTypesSteps(DofNames_p, dofType_p, Step_p);
    dofs->getDofTypesSteps(DofName_Phase, dofType_phase, Step_phase);

    //material parameters
    inputs.GetRequired(SolidMatName, {"Models", MyName, "Material"});
    inputs.GetRequired(FluidMatName, {"Models", MyName, "Fluid"});

    Fluid = new FluidMaterial(inputs, FluidMatName);
    Solid = new PhaseFieldMaterial(inputs, SolidMatName);

    PoroRelations = new PoroElasticRelations(inputs);
    PF_Util = new PhaseFieldUtility(inputs, SolidMatName);

    // forcing method
    std::string MethodName;
    ForceMethod = PorosityForce;
    bool Forcedefined = inputs.GetOptional(MethodName, {"properties", "Porosity", "FractureFlow", "Forcing"});
    if (Forcedefined){
        ForceMethod = ForcingMethodsNames[MethodName];
    }    

    //fracture flow model
    FractureFlowType = NoFlow;
    bool flowdefined = inputs.GetOptional(MethodName, {"properties", "Porosity", "FractureFlow", "FlowMethod"});
    if (flowdefined){
        FractureFlowType = FlowMethodsNames[MethodName];
    }

    double k0;
    switch (FractureFlowType){
        case NoFlow:
            break;
        case UniformFlow:
            inputs.GetRequired(uniform_exp, {"properties", "Porosity", "FractureFlow", "exp"});
            inputs.GetRequired(uniform_k, {"properties", "Porosity", "FractureFlow", "k_scale"});
            inputs.GetRequired(k0, {"properties", "Porosity",  "perm0"});
            uniform_k = uniform_k*k0;
            break;
        case CubicFlow:
            uniform_exp = 1.0;
            inputs.GetRequired(uniform_k, {"properties", "Porosity", "FractureFlow", "k_normal"});    
            break;
        case TurbulentFlow:
            uniform_exp = 1.0;
            inputs.GetRequired(uniform_k, {"properties", "Porosity", "FractureFlow", "k_normal"});    
            break;
    }

    CutOff = 1.0e-6;
    inputs.GetOptional(CutOff, {"properties", "Porosity", "FractureFlow", "CutOff"});

    UseOldH = true;
    inputs.GetOptional(UseOldH, {"properties", "Porosity", "FractureFlow", "OldH"});

    FluxDistMethod = SimpleDist;
    bool fluxdefined = inputs.GetOptional(MethodName, {"properties", "Porosity", "FractureFlow", "FluxDistribution"});
    if (fluxdefined){
        FluxDistMethod = DistroMethodsNames[MethodName];
    }

    //crack opening height
    HeightMethod = StrainCrackHeight;
    bool crackmethoddefined = inputs.GetOptional(MethodName, {"properties", "Porosity", "FractureFlow", "CrackMethod"});
    if (crackmethoddefined){
        HeightMethod = CrackMethodsNames[MethodName];
    }

    size_t n_elems = mesh->ElementGroups[ElemGroupIndex_p].NElems;
    size_t n_ip = mesh->ElementGroups[ElemGroupIndex_p].BaseElem->ipcount;   
    size_t nNodesU = mesh->ElementGroups[ElemGroupIndex_u].NNodes_per_elem;

    h_crack.resize(n_elems);
    h_crackOld.resize(n_elems);
    dh_crack_du.resize(n_elems);
    CrackNormal.resize(n_elems);
    CrackTangent.resize(n_elems);
    for (size_t i = 0; i < n_elems; i++){
        h_crack[i].resize(n_ip);
        h_crackOld[i].resize(n_ip);
        CrackNormal[i].resize(n_ip);
        CrackTangent[i].resize(n_ip);
        dh_crack_du[i].resize(n_ip);
        for (size_t j = 0; j < n_ip; j++){
            h_crack[i][j] = 0.0;
            h_crackOld[i][j] = 0.0;
            CrackNormal[i][j].setZero();
            CrackTangent[i][j].setZero();
            dh_crack_du[i][j].resize(2*nNodesU);
            dh_crack_du[i][j].setZero();
        }
    }
    CrackNeedsUpdate = true;

    maxCrack = 0.0;
    minCrack = 0.0;
}

void FractureFlow::Commit(int CommitType){
    if (CommitType==CommitTypes::TIMEDEP_COMMIT_TYPE){
        CrackNeedsUpdate = true;

        size_t NElems = mesh->ElementGroups[ElemGroupIndex_Phase].NElems;
        size_t NIP = mesh->ElementGroups[ElemGroupIndex_Phase].BaseElem->ipcount;
        for (size_t i = 0; i < NElems; i++){
            for (size_t j = 0; j < NIP; j++){
                h_crackOld[i][j] = h_crack[i][j];
            }
        }
    }
}

/// @brief Assemble the tangent stiffness matrix and residual force vector
/// @param K Tangent matrix
/// @param f residual force vector
/// @param cons constraints applied by this model [none]
/// @param step input: Step for which to assemble the tangential matrix
void FractureFlow::Assemble(Mat& K, Vec& f, Constrainer* cons, size_t step){
    double t = physics->time;
    double dXdt = physics->timeScheme->du_dt;
    if (step == Step_u || step == Step_phase){
        CrackNeedsUpdate = true;
    }
    if (step == Step_p && CrackNeedsUpdate){
        //Update_Crack_Heights();
    }

    if (step == Step_u){
        Assemble_U(f, K);
    }
    if (step == Step_p){
        Update_Crack_Heights();
        Assemble_P(f, K);
    }
}


void FractureFlow::Assemble_U(Vec &f, Mat &K){
    size_t ipcount = mesh->ElementGroups[ElemGroupIndex_p].BaseElem->ipcount;   
    size_t nNodes_u = mesh->ElementGroups[ElemGroupIndex_u].NNodes_per_elem;        
    size_t nNodes_p = mesh->ElementGroups[ElemGroupIndex_p].NNodes_per_elem;
    size_t nNodes_ph = mesh->ElementGroups[ElemGroupIndex_Phase].NNodes_per_elem;       

    std::vector<double> w(ipcount); //integration weights

    std::vector<Eigen::RowVectorXd> Nu(ipcount); for (size_t ip=0; ip<ipcount;  ip++) Nu[ip].resize(nNodes_u);  //displacement shape functions
    std::vector<Eigen::MatrixXd> Gu(ipcount); for (size_t ip=0; ip<ipcount;  ip++) Gu[ip].resize(2, nNodes_u);  //displacement shape function gradients
    Eigen::MatrixXd B(4, 2*nNodes_u);   //stress to strain mapping matrix
    Eigen::MatrixXd N_uu(2,2*nNodes_u); //state to displacement mapping matrix

    std::vector<Eigen::RowVectorXd> Np(ipcount); for (size_t ip=0; ip<ipcount;  ip++) Np[ip].resize(nNodes_p); //pressure shape functions
    std::vector<Eigen::MatrixXd> Gp(ipcount); for (size_t ip=0; ip<ipcount;  ip++) Gp[ip].resize(2, nNodes_p); //pressure shape function gradients

    std::vector<Eigen::RowVectorXd> Nph(ipcount); for (size_t ip=0; ip<ipcount;  ip++) Nph[ip].resize(nNodes_ph); //pressure shape functions
    std::vector<Eigen::MatrixXd> Gph(ipcount); for (size_t ip=0; ip<ipcount;  ip++) Gph[ip].resize(2, nNodes_ph); //pressure shape function gradients

    std::vector<size_t> El_u(nNodes_u), El_p(nNodes_p), El_ph(nNodes_ph); //nodes contained within this element

    std::vector<PetscInt> dofsU(2*nNodes_u);        //displacement degree of freedom indices
    std::vector<PetscInt> dofsP(nNodes_p);  //phase field degree of freedom indices
    std::vector<PetscInt> dofsPh(nNodes_ph);

    Eigen::VectorXd P(nNodes_p), POld(nNodes_p), U(2*nNodes_u), Ph(nNodes_ph); 

    Eigen::VectorXd F_U(2*nNodes_u);    //element force vector
    Eigen::MatrixXd K_UP(2*nNodes_u, nNodes_p);   //tangential matrix
    Eigen::MatrixXd K_UPh(2*nNodes_u, nNodes_ph);   //tangential matrix

    for (size_t el = 0; el < mesh->ElementGroups[ElemGroupIndex_p].NElems; el++){   //loop over all elements

        //get shape functions and gradients
        mesh->getShapeGrads(ElemGroupIndex_u, el, El_u, Nu, Gu, w);
        mesh->getShapeGrads(ElemGroupIndex_p, el, El_p, Np, Gp, w);
        mesh->getShapeGrads(ElemGroupIndex_Phase, el, El_ph, Nph, Gph, w);

        //obtain degrees of freedom and state vectors
        dofs->getDofForNodes(El_u, dofTypes_u, dofsU);
        dofs->getDofForNodes(El_p, dofType_p, dofsP);
        dofs->getDofForNodes(El_ph, dofType_phase, dofsPh);

        physics->StateVectors[Step_u].GetValues(dofsU, U);
        physics->StateVectors[Step_p].GetValues(dofsP, P);
        physics->StateVectorsOld[Step_p].GetValues(dofsP, POld);
        physics->StateVectors[Step_phase].GetValues(dofsPh, Ph);

        //zero matrices before assembly
        F_U.setZero();
        K_UP.setZero();
        K_UPh.setZero();

        for (size_t ip = 0; ip < ipcount; ip++){
            double p = Np[ip]*P;
            Eigen::Vector2d gradP = Gp[ip]*P;

            double phi = Nph[ip]*Ph;
            Eigen::Vector2d gradPhi = Gph[ip]*Ph;
            Eigen::Vector2d outwardnormal_vec = -1.0*gradPhi; outwardnormal_vec.normalize();

            double dSw, ddSw;
            double SwOld =  PoroRelations->GetSaturation(Np[ip]*POld, dSw, ddSw);
            double Sw = PoroRelations->GetSaturation(p, dSw, ddSw);

            //distributor
            double dist;
            Eigen::VectorXd ddist_dphi(nNodes_ph);
            Eigen::MatrixXd Unused(nNodes_ph,nNodes_ph);
            switch (FluxDistMethod){
                case SimpleDist:{
                    dist = phi/Solid->pf_l;
                    ddist_dphi = Nph[ip]/Solid->pf_l;
                } break;
                case PhaseFieldDist:{
                    dist = PF_Util->GetDistributionFunction(ddist_dphi, Unused, Nph[ip], Gph[ip], Ph);
                } break;
            }

            B.setZero();
            B(0,Eigen::seq(0,nNodes_u-1)) = Gu[ip](0, Eigen::indexing::all); B(3,Eigen::seq(0,nNodes_u-1)) = Gu[ip](1, Eigen::indexing::all);
            B(1,Eigen::seq(nNodes_u,2*nNodes_u-1)) = Gu[ip](1, Eigen::indexing::all); B(3,Eigen::seq(nNodes_u,2*nNodes_u-1)) = Gu[ip](0, Eigen::indexing::all);

            N_uu.setZero();
            N_uu(0,Eigen::seq(0,nNodes_u-1)) = Nu[ip];
            N_uu(1,Eigen::seq(nNodes_u,2*nNodes_u-1)) = Nu[ip];

            //fracture forces
            if (phi>CutOff){
                if (ForceMethod == PorosityForce){
                    if (p>0 && phi<0.9){
                        F_U   += -w[ip]*phi*Sw*B.transpose()*i*p;
                        K_UP  += -w[ip]*phi*B.transpose()*i*Np[ip]*(Sw+p*dSw);
                    }
                } else if (ForceMethod == ConsistentForce){ 
                    if (p>0 && phi<0.9){
                        double sc = 2.0;
                        Eigen::Vector2d F_Crack, dF_dp;

                        F_Crack = 2.0*sc*outwardnormal_vec*Sw*p*dist;
                        dF_dp = 2.0*sc*outwardnormal_vec*(Sw+p*dSw)*dist;

                        F_U += -w[ip]*N_uu.transpose()*F_Crack;
                        K_UP += -w[ip]*N_uu.transpose()*dF_dp*Np[ip];
                    }
                }
            }
        }
        VecAdd(f, dofsU, F_U);
        if(Step_u==Step_p){
            MatAdd(K, dofsU, dofsP, K_UP);
        }
        if(Step_u==Step_phase){
            MatAdd(K, dofsU, dofsPh, K_UPh);
        }
    }
}

void FractureFlow::Assemble_P(Vec &f, Mat &K){
    size_t ipcount = mesh->ElementGroups[ElemGroupIndex_p].BaseElem->ipcount;   
    size_t nNodes_u = mesh->ElementGroups[ElemGroupIndex_u].NNodes_per_elem;        
    size_t nNodes_p = mesh->ElementGroups[ElemGroupIndex_p].NNodes_per_elem;
    size_t nNodes_ph = mesh->ElementGroups[ElemGroupIndex_Phase].NNodes_per_elem;

    std::vector<double> w(ipcount); //integration weights

    std::vector<Eigen::RowVectorXd> Nu(ipcount); for (size_t ip=0; ip<ipcount;  ip++) Nu[ip].resize(nNodes_u);  //displacement shape functions
    std::vector<Eigen::MatrixXd> Gu(ipcount); for (size_t ip=0; ip<ipcount;  ip++) Gu[ip].resize(2, nNodes_u);  //displacement shape function gradients
    Eigen::MatrixXd B(4, 2*nNodes_u);   //displacement to strain mapping matrix

    std::vector<Eigen::RowVectorXd> Np(ipcount); for (size_t ip=0; ip<ipcount;  ip++) Np[ip].resize(nNodes_p); //pressure shape functions
    std::vector<Eigen::MatrixXd> Gp(ipcount); for (size_t ip=0; ip<ipcount;  ip++) Gp[ip].resize(2, nNodes_p); //pressure shape function gradients

    std::vector<Eigen::RowVectorXd> Nph(ipcount); for (size_t ip=0; ip<ipcount;  ip++) Nph[ip].resize(nNodes_ph); //pressure shape functions
    std::vector<Eigen::MatrixXd> Gph(ipcount); for (size_t ip=0; ip<ipcount;  ip++) Gph[ip].resize(2, nNodes_ph); //pressure shape function gradients

    std::vector<size_t> El_u(nNodes_u), El_p(nNodes_p), El_ph(nNodes_ph); //nodes contained within this element

    std::vector<PetscInt> dofsU(2*nNodes_u);        //displacement degree of freedom indices
    std::vector<PetscInt> dofsP(nNodes_p);  //phase field degree of freedom indices
    std::vector<PetscInt> dofsPh(nNodes_ph);

    Eigen::VectorXd P(nNodes_p), POld(nNodes_p), U(2*nNodes_u), Ph(nNodes_ph); 

    Eigen::VectorXd F_P(nNodes_p);    //element force vector
    Eigen::MatrixXd K_PP(nNodes_p, nNodes_p);   //tangential matrix
    Eigen::MatrixXd K_PU(nNodes_p, 2*nNodes_u);   //tangential matrix
    Eigen::MatrixXd K_PPh(nNodes_p, nNodes_ph);

    Eigen::VectorXd WLumped(nNodes_p), WLumpedH(nNodes_p);

    for (size_t el = 0; el < mesh->ElementGroups[ElemGroupIndex_p].NElems; el++){   //loop over all elements

        //get shape functions and gradients
        mesh->getShapeGrads(ElemGroupIndex_u, el, El_u, Nu, Gu, w);
        mesh->getShapeGrads(ElemGroupIndex_p, el, El_p, Np, Gp, w);
        mesh->getShapeGrads(ElemGroupIndex_Phase, el, El_ph, Nph, Gph, w);

        //obtain degrees of freedom and state vectors
        dofs->getDofForNodes(El_u, dofTypes_u, dofsU);
        dofs->getDofForNodes(El_p, dofType_p, dofsP);
        dofs->getDofForNodes(El_ph, dofType_phase, dofsPh);

        physics->StateVectors[Step_u].GetValues(dofsU, U);
        physics->StateVectors[Step_p].GetValues(dofsP, P);
        physics->StateVectorsOld[Step_p].GetValues(dofsP, POld);
        physics->StateVectors[Step_phase].GetValues(dofsPh, Ph);

        //zero matrices before assembly
        F_P.setZero();
        K_PP.setZero();
        K_PU.setZero();
        K_PPh.setZero();

        WLumped.setZero();
        WLumpedH.setZero();

        for (size_t ip = 0; ip < ipcount; ip++){
            double p = Np[ip]*P;
            Eigen::Vector2d gradP = Gp[ip]*P;

            double phi = Nph[ip]*Ph;
            Eigen::Vector2d gradPhi = Gph[ip]*Ph;

            double dSw, ddSw;
            double SwOld =  PoroRelations->GetSaturation(Np[ip]*POld, dSw, ddSw);
            double Sw = PoroRelations->GetSaturation(p, dSw, ddSw);

            //distributor
            double dist, dist_noCap;
            Eigen::VectorXd ddist_dphi(nNodes_ph);
            Eigen::MatrixXd Unused(nNodes_ph,nNodes_ph);
            
            switch (FluxDistMethod){
                case SimpleDist:{
                    dist_noCap = phi/Solid->pf_l;
                    ddist_dphi = Nph[ip]/Solid->pf_l;
                } break;
                case PhaseFieldDist:{
                    dist_noCap = PF_Util->GetDistributionFunction(ddist_dphi, Unused, Nph[ip], Gph[ip], Ph);
                } break;
            }

            if (phi>CutOff){
                dist = dist_noCap;
            } else {
                dist = 0.0;
                ddist_dphi.setZero();
            }

            // //capacity
            // F_P   += w[ip]*Np[ip].transpose()*dist/physics->timeScheme->dt*(h_crack[el][ip]*Sw-h_crackOld[el][ip]*SwOld);
            // K_PP  += w[ip]*Np[ip].transpose()*dist/physics->timeScheme->dt*Np[ip]*dSw*h_crack[el][ip];
            // K_PU  += w[ip]*Np[ip].transpose()*dist/physics->timeScheme->dt*dh_crack_du[el][ip]*Sw;
            // K_PPh += w[ip]*Np[ip].transpose()*ddist_dphi*(Sw*h_crack[el][ip]-h_crackOld[el][ip]*SwOld)/physics->timeScheme->dt;

            // //compressibility
            // F_P += w[ip]*dist*(h_crack[el][ip]*Sw)/bulk_w * Np[ip].transpose()*Np[ip]*(P-POld)/physics->timeScheme->dt;
            // K_PU+= w[ip]*dist*(Sw)/bulk_w*Np[ip].transpose()*(Np[ip]*(P-POld)/physics->timeScheme->dt)*dh_crack_du[el][ip];
            // K_PP+= w[ip]*dist*(h_crack[el][ip]*dSw)/bulk_w * Np[ip].transpose()*Np[ip]*(Np[ip]*(P-POld))/physics->timeScheme->dt
            //      + w[ip]*dist*(h_crack[el][ip]*Sw)/bulk_w * Np[ip].transpose()*Np[ip]/physics->timeScheme->dt;

            //flow
            Eigen::Vector2d q;
            Eigen::Vector2d dq_dp;
            Eigen::Matrix2d dq_dgradp;
            Eigen::Vector2d dq_dphi;
            Eigen::Matrix2d dq_dgradphi;
            Eigen::MatrixXd dq_dU(2,2*nNodes_u);

            double hflow;
            Eigen::RowVectorXd dhflow_du(2*nNodes_u);
            if (UseOldH){
                hflow = h_crackOld[el][ip];
                dhflow_du.setZero();
            } else {
                hflow = h_crack[el][ip];
                dhflow_du = dh_crack_du[el][ip];
            }
            GetFractureFluidFlux(p, gradP, phi, gradPhi, hflow, dhflow_du, CrackTangent[el][ip], q, dq_dp, dq_dgradp, dq_dphi, dq_dgradphi, dq_dU);

            F_P  += -w[ip]*dist*Gp[ip].transpose()*q;
            K_PP += -w[ip]*dist*Gp[ip].transpose()*(dq_dp*Np[ip] + dq_dgradp*Gp[ip]);
            K_PU += -w[ip]*dist*Gp[ip].transpose()*dq_dU;
            //K_PPh += -w[ip]*dist*Gp[ip].transpose()*(dq_dphi*Nph[ip] + dq_dgradphi*Gph[ip]) 
            //       + -w[ip]*Gp[ip].transpose()*q*ddist_dphi;

            WLumped += w[ip]*dist_noCap*Np[ip];
            WLumpedH+= w[ip]*dist_noCap*Np[ip]*hflow;
        }

        //added compressibility for stabilisation
        for (size_t i = 0; i < nNodes_p; i++){
            F_P(i)      += (WLumpedH(i)*0+WLumped(i))/Fluid->Bulk * (P(i)-POld(i))/physics->timeScheme->dt;
            K_PP(i,i)   += (WLumpedH(i)*0+WLumped(i))/Fluid->Bulk/physics->timeScheme->dt;
        }
        

        VecAdd(f, dofsP, F_P);
        MatAdd(K, dofsP, dofsP, K_PP);
        if(Step_u==Step_p){
            MatAdd(K, dofsP, dofsU, K_PU);
        }
        if(Step_p==Step_phase){
            MatAdd(K, dofsP, dofsPh, K_PPh);
        }
    }
}

void FractureFlow::GetFractureFluidFlux(double p, Eigen::Vector2d gradP, double phi, Eigen::Vector2d gradPhi, double h, Eigen::RowVectorXd dh_du, Eigen::Vector2d tangent,
            Eigen::Vector2d& q, Eigen::Vector2d& dq_dp, Eigen::Matrix2d& dq_dgradp, 
            Eigen::Vector2d& dq_dphi, Eigen::Matrix2d& dq_dgradphi, Eigen::MatrixXd& dq_dU){
    q.setZero();
    dq_dp.setZero();
    dq_dgradp.setZero();
    dq_dphi.setZero();
    dq_dgradphi.setZero();
    dq_dU.setZero();

    phi = std::max(0.0,std::min(1.0,phi));
    double dSw_dp, ddSw_ddp;
    double Sw = PoroRelations->GetSaturation(p, dSw_dp, ddSw_ddp);
    Sw = std::max(0.1,Sw-PoroRelations->S_0);

    switch (FractureFlowType){
        case NoFlow:{
            //assume cracks do not enhance fluid flow
        } break;
        case UniformFlow:{
            //assume uniform flow (i.e. as if fractures=damage)
            if (phi>CutOff){
                double k_eff = uniform_k*std::pow(phi, uniform_exp);
                double dk_dphi = uniform_exp*uniform_k*std::pow(phi, uniform_exp-1.0);

                q = -k_eff*Sw*(gradP - Fluid->Density*g);
                dq_dp = -k_eff*dSw_dp*(gradP - Fluid->Density*g);
                dq_dgradp = -k_eff*Sw*Eigen::Matrix2d::Identity();
                dq_dphi = -dk_dphi*Sw*(gradP - Fluid->Density*g);
            }
        } break;
        case (CubicFlow):{
            if (phi>CutOff){
                double dh=1.0;
                if (h<1.0e-5){
                    h=1.0e-5;
                    dh = 0.0;
                }

                q = -Sw*std::pow(h,3)/12.0/Fluid->visc * (tangent*tangent.transpose())*(gradP - Fluid->Density*g);
                dq_dp = -dSw_dp*std::pow(h,3)/12.0/Fluid->visc * (tangent*tangent.transpose())*(gradP - Fluid->Density*g);
                dq_dgradp = -Sw*std::pow(h,3)/12.0/Fluid->visc * (tangent*tangent.transpose());
                dq_dU = -Sw*std::pow(h,2)*dh/4.0/Fluid->visc * ((tangent*tangent.transpose())*(gradP - Fluid->Density*g)) * dh_du ;

                // tangent flow
                double k_eff = uniform_k;//*std::pow(phi, uniform_exp);
                double dk_dphi = 0.0;//uniform_exp*uniform_k*std::pow(phi, uniform_exp-1.0);

                q           += -Sw* k_eff   * (Eigen::Matrix2d::Identity() - tangent*tangent.transpose())*(gradP - Fluid->Density*g);
                dq_dp       += -k_eff*dSw_dp* (Eigen::Matrix2d::Identity() - tangent*tangent.transpose())*(gradP - Fluid->Density*g);
                dq_dgradp   += -k_eff*Sw    * (Eigen::Matrix2d::Identity() - tangent*tangent.transpose())*Eigen::Matrix2d::Identity();
                dq_dphi     += -dk_dphi*Sw  * (Eigen::Matrix2d::Identity() - tangent*tangent.transpose())*(gradP - Fluid->Density*g);
            }
        } break;
        case (TurbulentFlow):{
            if (phi>CutOff){
                double dh=1.0;
                if (h<1.0e-4){
                    h=1.0e-4;
                    dh = 0.0;
                }

                double kWall = 0.01;
                double f0 = 0.143;

                double prefac = 2.0*std::pow(Fluid->Density, -0.5)*std::pow(kWall, -1.0/6.0)*std::pow(f0, -0.5);

                double pTangent = tangent.transpose()*(gradP - Fluid->Density*g);
                double pTangAbs = std::abs(pTangent);
                if (pTangAbs<1.0e-6){
                    pTangAbs = 1.0e-6;
                }

                q = -Sw * prefac * tangent * std::pow(h,5.0/3.0) * std::pow(pTangAbs, -0.5)*pTangent;
                dq_dp = -dSw_dp * prefac * tangent * std::pow(h,5.0/3.0) * std::pow(pTangAbs, -0.5)*pTangent;
                dq_dgradp = -Sw * prefac * std::pow(h,5.0/3.0)  * 0.5 * std::pow(pTangAbs, -0.5) * (tangent*tangent.transpose());

                dq_dU = -Sw * prefac * tangent * 5.0/3.0 * std::pow(h,2.0/3.0) * std::pow(pTangAbs, -0.5)*pTangent * dh * dh_du;

                // tangent flow
                double k_eff = uniform_k;//*std::pow(phi, uniform_exp);
                double dk_dphi = 0.0;//uniform_exp*uniform_k*std::pow(phi, uniform_exp-1.0);

                q           += -Sw* k_eff   * (Eigen::Matrix2d::Identity() - tangent*tangent.transpose())*(gradP - Fluid->Density*g);
                dq_dp       += -k_eff*dSw_dp* (Eigen::Matrix2d::Identity() - tangent*tangent.transpose())*(gradP - Fluid->Density*g);
                dq_dgradp   += -k_eff*Sw    * (Eigen::Matrix2d::Identity() - tangent*tangent.transpose())*Eigen::Matrix2d::Identity();
                dq_dphi     += -dk_dphi*Sw  * (Eigen::Matrix2d::Identity() - tangent*tangent.transpose())*(gradP - Fluid->Density*g);
            }
        } break;
        default:{
            throw std::invalid_argument(ModelName+": fracture flow model not implemented\n");
        } break;
    }
}

void FractureFlow::Update_Crack_Heights(){
    switch (HeightMethod){
        case StrainCrackHeight:{
            Update_Crack_Heights_StrainBased();
        }break;
        case IntegralCrackHeight:{
            throw std::invalid_argument(ModelName+": IntegralCrackHeight not implemented\n");
        }break;
    }
    maxCrack = max(h_crack);
    minCrack = min(h_crack);
    MPI_Allreduce(MPI_IN_PLACE, &maxCrack, 1, MPI_DOUBLE, MPI_MAX, PETSC_COMM_WORLD);
    MPI_Allreduce(MPI_IN_PLACE, &minCrack, 1, MPI_DOUBLE, MPI_MIN, PETSC_COMM_WORLD);
    std::stringstream ss; ss << "\t" << "Crack Opening Height" << ", max: " << maxCrack << "  , min: : " << minCrack << " \n";
    Logs.PrintSingle(ss.str(),3);
}

void FractureFlow::Update_Crack_Heights_StrainBased(){
    size_t ipcount = mesh->ElementGroups[ElemGroupIndex_p].BaseElem->ipcount;   
    size_t nNodes_u = mesh->ElementGroups[ElemGroupIndex_u].NNodes_per_elem;        
    size_t nNodes_ph = mesh->ElementGroups[ElemGroupIndex_Phase].NNodes_per_elem;

    std::vector<double> w(ipcount); 

    std::vector<Eigen::RowVectorXd> Nu(ipcount); for (size_t ip=0; ip<ipcount;  ip++) Nu[ip].resize(nNodes_u);  //displacement shape functions
    std::vector<Eigen::MatrixXd> Gu(ipcount); for (size_t ip=0; ip<ipcount;  ip++) Gu[ip].resize(2, nNodes_u);  //displacement shape function gradients
    Eigen::MatrixXd B(4, 2*nNodes_u);   //displacement to strain mapping matrix

    std::vector<Eigen::RowVectorXd> Nph(ipcount); for (size_t ip=0; ip<ipcount;  ip++) Nph[ip].resize(nNodes_ph); //pressure shape functions
    std::vector<Eigen::MatrixXd> Gph(ipcount); for (size_t ip=0; ip<ipcount;  ip++) Gph[ip].resize(2, nNodes_ph); //pressure shape function gradients

    std::vector<size_t> El_u(nNodes_u), El_ph(nNodes_ph); //nodes contained within this element

    std::vector<PetscInt> dofsU(2*nNodes_u);
    std::vector<PetscInt> dofsPh(nNodes_ph);

    Eigen::VectorXd U(2*nNodes_u), Ph(nNodes_ph); 

    Eigen::Matrix2d NormalToTangent = Eigen::Rotation2D(0.5*M_PI).toRotationMatrix();

    for (size_t el = 0; el < mesh->ElementGroups[ElemGroupIndex_p].NElems; el++){   //loop over all elements
        //get shape functions and gradients
        mesh->getShapeGrads(ElemGroupIndex_u, el, El_u, Nu, Gu, w);
        mesh->getShapeGrads(ElemGroupIndex_Phase, el, El_ph, Nph, Gph, w);

        //obtain degrees of freedom and state vectors
        dofs->getDofForNodes(El_u, dofTypes_u, dofsU);
        dofs->getDofForNodes(El_ph, dofType_phase, dofsPh);

        physics->StateVectors[Step_u].GetValues(dofsU, U);
        physics->StateVectors[Step_phase].GetValues(dofsPh, Ph);

        double l_scale = std::sqrt(sum(w)); 

        for (size_t ip = 0; ip < ipcount; ip++){
            double phi = Nph[ip]*Ph;
            if (phi<CutOff){
                h_crack[el][ip] = 0.0;
                CrackNormal[el][ip] = Eigen::Vector2d::UnitX();
                CrackTangent[el][ip] = NormalToTangent*CrackNormal[el][ip];

                dh_crack_du[el][ip].setZero();
            } else {
                B.setZero();
                B(0,Eigen::seq(0,nNodes_u-1)) = Gu[ip](0, Eigen::indexing::all); B(3,Eigen::seq(0,nNodes_u-1)) = Gu[ip](1, Eigen::indexing::all);
                B(1,Eigen::seq(nNodes_u,2*nNodes_u-1)) = Gu[ip](1, Eigen::indexing::all); B(3,Eigen::seq(nNodes_u,2*nNodes_u-1)) = Gu[ip](0, Eigen::indexing::all);

                Eigen::Vector4d strain = B*U;
                Eigen::Vector2d GradPhi = Gph[ip]*Ph;

                Eigen::Vector2d n = GradPhi; n.normalize();
                Eigen::Vector2d t = NormalToTangent*n;

                CrackNormal[el][ip] = n;
                CrackTangent[el][ip] = t;

                Eigen::RowVector4d nn; nn.setZero(); nn(0)=n(0)*n(0); nn(1)=n(1)*n(1); nn(3)=n(0)*n(1);

                h_crack[el][ip] = l_scale*nn*strain;  //=l_scale*(strain(0)*n(0)*n(0) + strain(1)*n(1)*n(1) + strain(3)*n(0)*n(1));
                dh_crack_du[el][ip] = l_scale*nn*B;
                if (h_crack[el][ip]<0.0){
                    h_crack[el][ip] = 0.0;
                    dh_crack_du[el][ip].setZero();
                }
            }
        }
    }
}

/// @brief Save integration-point specific values to output files (for later post-processing)
/// @param SaveLoc input: location of the variables to save (ip/nodes)
/// @param DataName input: name of parameters to save (not necesarily coming from this model)
/// @param ElemGroup input: element group to save outputs for
/// @param Data in/outputs: object to save data into
/// @return output: has this saved any data?
bool FractureFlow::SaveData(std::string SaveLoc, std::string DataName, size_t ElemGroup, std::vector<std::vector<double>>& Data){


    return false;
}

size_t FractureFlow::hasTimeData(std::vector<std::string>& DataNames){
    size_t nData = 1;
    DataNames.resize(nData);     
    DataNames[0] = MyName+"/h_crack";
    return nData;
}

void FractureFlow::GetTimeData(std::vector<double>& DataValues){
    size_t nData = 1;
    DataValues.resize(0);
    DataValues.push_back(maxCrack);
}