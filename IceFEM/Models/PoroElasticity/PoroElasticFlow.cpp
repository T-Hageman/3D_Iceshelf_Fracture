#include "PoroElasticFlow.h"
#include "../../Physics/physics.h"

/// @brief Registers the model into the model creator
void Register_PoroElasticFlow(){
    ModelNames.push_back("PoroElasticity/PoroElasticFlow");
    ModelCreators.push_back(New_PoroElasticFlow);
}

/// @brief Creates a new phasefield model
/// @param My_Physics input: physics object
/// @param MyNameIn input: name of this model, from where to use input properties
/// @return pointer to the newly created model
BaseModel* New_PoroElasticFlow(Physics& My_Physics, std::string MyNameIn){
    return new PoroElasticFlow(My_Physics, MyNameIn);
}

/// @brief Initializer, forwards to baseModel
/// @param My_Physics //input: physics object, reference copied into model
/// @param MyName   //name of this model, from where to use input properties
PoroElasticFlow::PoroElasticFlow(Physics& My_Physics, std::string MyName): BaseModel(My_Physics, MyName){
    ModelName = "PoroElasticity/PoroElasticFlow";
}

PoroElasticFlow::~PoroElasticFlow(){

}

/// @brief Initialize this model from scratch
/// @param inputs input: JSON object representing the input file
void PoroElasticFlow::init(inputData& inputs){
    Setup(inputs);

    std::vector<size_t> UniqueNodes_u = mesh->ElementGroups[ElemGroupIndex_u].GetUniqueNodes();
    dofs->AddDofs(UniqueNodes_u, dofTypes_u);

    std::vector<size_t> UniqueNodes_p = mesh->ElementGroups[ElemGroupIndex_p].GetUniqueNodes();
    dofs->AddDofs(UniqueNodes_p, dofType_p);

    std::vector<size_t> UniqueNodes_por = mesh->ElementGroups[ElemGroupIndex_Por].GetUniqueNodes();
    dofs->AddDofs(UniqueNodes_por, dofType_por);

    if (HasPF){
        std::vector<size_t> UniqueNodes_phase = mesh->ElementGroups[ElemGroupIndex_Phase].GetUniqueNodes();
        dofs->AddDofs(UniqueNodes_phase, dofType_Phase);
    }
}

/// @brief Loads model from a previous restart savefile
/// @param inputs input: JSON object representing the input file
/// @param data  input: restart data from where to load variables
void PoroElasticFlow::load(inputData& inputs, SaveDataFile& data){
    Setup(inputs);
}

/// @brief Save model to a restart file
/// @param data input: pointer to object in which to save restart data
void PoroElasticFlow::save(SaveDataFile& data){

}

/// @brief Performs set-up of this model based on input file
/// @param inputs input: Input json data file
void PoroElasticFlow::Setup(inputData& inputs){

    //get indices for relevant element groups
    std::string ElemGroupName;
    inputs.GetRequired(ElemGroupName, {"Models", MyName, "ElementGroup_p"});
    ElemGroupIndex_p = mesh->GetElementGroupIdx(ElemGroupName);

    inputs.GetRequired(ElemGroupName, {"Models", MyName, "ElementGroup_u"});
    ElemGroupIndex_u = mesh->GetElementGroupIdx(ElemGroupName);

    inputs.GetRequired(ElemGroupName, {"Models", MyName, "ElementGroup_poros"});
    ElemGroupIndex_Por = mesh->GetElementGroupIdx(ElemGroupName);

    HasPF = false;
    if (dofs->hasDofType(DofNames_phase)){
        HasPF = true;
        inputs.GetRequired(ElemGroupName, {"Models", MyName, "ElementGroup_phase"});
        ElemGroupIndex_Phase = mesh->GetElementGroupIdx(ElemGroupName);
    } else {
        ElemGroupIndex_Phase = ElemGroupIndex_Por;
    }


    //get relevant degree of freedmo steps and indices
    std::vector<size_t> dofSteps;
    dofs->getDofTypesSteps(DofNames_u, dofTypes_u, dofSteps);
    if (dofSteps[0] != dofSteps[1]) throw std::invalid_argument(ModelName+" requires "+ DofNames_u[0] + " and " + DofNames_u[1] + " to be in the same solver step\n");
    Step_u = dofSteps[0];

    dofs->getDofTypesSteps(DofNames_p, dofType_p, Step_p);
    dofs->getDofTypesSteps(DofName_Por, dofType_por, Step_Por);

    if (HasPF){
        dofs->getDofTypesSteps(DofNames_phase, dofType_Phase, Step_Phase);
    } else {
        Step_Phase = 99;
    }

    //material parameters
    inputs.GetRequired(SolidMatName, {"Models", MyName, "Material"});
    inputs.GetRequired(FluidMatName, {"Models", MyName, "Fluid"});

    Fluid = new FluidMaterial(inputs, FluidMatName);
    Solid = new SolidMaterial(inputs, SolidMatName);
    PoroRelations = new PoroElasticRelations(inputs);

    inputs.GetRequired(perm0, {"properties", "Porosity", "perm0"});

    if (HasPF){
        PF_Util = new PhaseFieldUtility(inputs, SolidMatName, MyName);

        std::string DegFunctionName;
        inputs.GetRequired(DegFunctionName, {"properties", "PhaseField", "GravityDamage"});
        if (DamageMethodNames.count(DegFunctionName)){
            GravDam = DamageMethodNames[DegFunctionName];
        } else {
            throw std::invalid_argument("Damage function type "+DegFunctionName+" not defined,");
        }

        inputs.GetRequired(DegFunctionName, {"properties", "PhaseField", "PressureDamage"});
        if (DamageMethodNames.count(DegFunctionName)){
            PresDam = DamageMethodNames[DegFunctionName];
        } else {
            throw std::invalid_argument("Damage function type "+DegFunctionName+" not defined,");
        }

    }
}

/// @brief Assemble the tangent stiffness matrix and residual force vector
/// @param K Tangent matrix
/// @param f residual force vector
/// @param cons constraints applied by this model [none]
/// @param step input: Step for which to assemble the tangential matrix
void PoroElasticFlow::Assemble(Mat& K, Vec& f, Constrainer* cons, size_t step){
    if (step==Step_u){
        Assemble_U(f, K);
    }
    if (step==Step_p){
        Assemble_P(f, K);
    }
}

/// @brief Assemble the displacement part of the tangent stiffness matrix and residual force vector
/// @param f residual force vector
/// @param K Tangent matrix
void PoroElasticFlow::Assemble_U(Vec &f, Mat &K){
    size_t ipcount = mesh->ElementGroups[ElemGroupIndex_p].BaseElem->ipcount;   //number of integration points
    size_t nNodes_u = mesh->ElementGroups[ElemGroupIndex_u].NNodes_per_elem;        //number of nodes per displacement element
    size_t nNodes_p = mesh->ElementGroups[ElemGroupIndex_p].NNodes_per_elem;//number of nodes per pressure element
    size_t nNodes_por = mesh->ElementGroups[ElemGroupIndex_Por].NNodes_per_elem;//number of nodes per pressure element
    size_t nNodes_phase = mesh->ElementGroups[ElemGroupIndex_Phase].NNodes_per_elem;//number of nodes per phasefield element

    std::vector<double> w(ipcount); //integration weights

    std::vector<Eigen::RowVectorXd> Nu(ipcount); for (size_t ip=0; ip<ipcount;  ip++) Nu[ip].resize(nNodes_u);  //displacement shape functions
    std::vector<Eigen::MatrixXd> Gu(ipcount); for (size_t ip=0; ip<ipcount;  ip++) Gu[ip].resize(dim, nNodes_u);  //displacement shape function gradients
    Eigen::MatrixXd B(4, 2*nNodes_u);   //stress to strain mapping matrix
    Eigen::MatrixXd N_uu(2,2*nNodes_u); //state to displacement mapping matrix

    std::vector<Eigen::RowVectorXd> Np(ipcount); for (size_t ip=0; ip<ipcount;  ip++) Np[ip].resize(nNodes_p); //pressure shape functions
    std::vector<Eigen::MatrixXd> Gp(ipcount); for (size_t ip=0; ip<ipcount;  ip++) Gp[ip].resize(dim, nNodes_p); //pressure shape function gradients

    std::vector<Eigen::RowVectorXd> Npor(ipcount); for (size_t ip=0; ip<ipcount;  ip++) Npor[ip].resize(nNodes_por); //pressure shape functions
    std::vector<Eigen::MatrixXd> Gpor(ipcount); for (size_t ip=0; ip<ipcount;  ip++) Gpor[ip].resize(dim, nNodes_por); //pressure shape function gradients

    std::vector<Eigen::RowVectorXd> Nphase(ipcount); for (size_t ip=0; ip<ipcount;  ip++) Nphase[ip].resize(nNodes_phase); //phasefield shape functions
    std::vector<Eigen::MatrixXd> Gphase(ipcount); for (size_t ip=0; ip<ipcount;  ip++) Gphase[ip].resize(dim, nNodes_phase); //phasefield shape function gradients

    std::vector<size_t> El_u(nNodes_u), El_p(nNodes_p), El_por(nNodes_por), El_phase(nNodes_phase); //nodes contained within this element

    std::vector<PetscInt> dofsU(2*nNodes_u);        //displacement degree of freedom indices
    std::vector<PetscInt> dofsP(nNodes_p);  //phase field degree of freedom indices
    std::vector<PetscInt> dofsPor(nNodes_por);
    std::vector<PetscInt> dofsPhase(nNodes_phase); 

    Eigen::VectorXd P(nNodes_p), Por(nNodes_por), Phase(nNodes_phase);

    Eigen::VectorXd F_U(2*nNodes_u);    //element force vector
    Eigen::MatrixXd K_UP(2*nNodes_u, nNodes_p);   //tangential matrix, displacement/displacement component
    Eigen::MatrixXd K_UPor(2*nNodes_u, nNodes_por);

    for (size_t el = 0; el < mesh->ElementGroups[ElemGroupIndex_u].NElems; el++){   //loop over all elements

        //get shape functions and gradients
        mesh->getShapeGrads(ElemGroupIndex_u, el, El_u, Nu, Gu, w);
        mesh->getShapeGrads(ElemGroupIndex_p, el, El_p, Np, Gp, w);
        mesh->getShapeGrads(ElemGroupIndex_Por, el, El_por, Npor, Gpor, w);

        //obtain degrees of freedom and state vectors
        dofs->getDofForNodes(El_u, dofTypes_u, dofsU);
        dofs->getDofForNodes(El_p, dofType_p, dofsP);
        dofs->getDofForNodes(El_por, dofType_por, dofsPor);

        physics->StateVectors[Step_p].GetValues(dofsP, P);
        physics->StateVectors[Step_Por].GetValues(dofsPor, Por);

        if (HasPF){
            mesh->getShapeGrads(ElemGroupIndex_Phase, el, El_phase, Nphase, Gphase, w);
            dofs->getDofForNodes(El_phase, dofType_Phase, dofsPhase);
            physics->StateVectors[Step_Phase].GetValues(dofsPhase, Phase);
        }
        
        //zero matrices before assembly
        F_U.setZero();
        K_UP.setZero();
        K_UPor.setZero();

        for (size_t ip = 0; ip < ipcount; ip++){
            double damg = 1.0, damp=1.0, unused, unused2;
            if (HasPF){
                PF_Util->GenericDamageFunction(Nphase[ip]*Phase, GravDam, damg, unused, unused2);
                PF_Util->GenericDamageFunction(Nphase[ip]*Phase, PresDam, damp, unused, unused2);
            }
            double p=Np[ip]*P;
            double dSw, ddSw;
            double Sw = PoroRelations->GetSaturation(p ,dSw, ddSw);

            double porosity;
            porosity = Npor[ip]*Por;

            double Biot, dBiot_dPoros;
            Biot = PoroRelations->GetBiotCoefficient(porosity, dBiot_dPoros);

            //special matrices
            B.setZero();
            B(0,Eigen::seq(0,nNodes_u-1)) = Gu[ip](0, Eigen::indexing::all); B(3,Eigen::seq(0,nNodes_u-1)) = Gu[ip](1, Eigen::indexing::all);
            B(1,Eigen::seq(nNodes_u,2*nNodes_u-1)) = Gu[ip](1, Eigen::indexing::all); B(3,Eigen::seq(nNodes_u,2*nNodes_u-1)) = Gu[ip](0, Eigen::indexing::all);

            N_uu.setZero();
            N_uu(0,Eigen::seq(0,nNodes_u-1)) = Nu[ip];
            N_uu(1,Eigen::seq(nNodes_u,2*nNodes_u-1)) = Nu[ip];

            //pressure-based deformation
            if (p>0){
                // F_U   += -w[ip]*damp*Biot*Sw*B.transpose()*i*p;
                // K_UP  += -w[ip]*damp*Biot*B.transpose()*i*Np[ip]*(Sw+p*dSw);
                // K_UPor+= -w[ip]*damp*dBiot_dPoros*Sw*B.transpose()*i*p*Npor[ip];
            }

            //Correcting for solid porosity and adding water gravity
            F_U   += -w[ip]*N_uu.transpose()*damg*g*Sw*porosity*Fluid->Density;
            K_UP  += -w[ip]*N_uu.transpose()*damg*g*Np[ip]*dSw*porosity*Fluid->Density;
            K_UPor+= -w[ip]*N_uu.transpose()*damg*g*Npor[ip]*Sw*Fluid->Density;
        }
        
        //add to total vector and matrix
        VecAdd(f, dofsU, F_U);
        if(Step_u==Step_p){
            MatAdd(K, dofsU, dofsP, K_UP);
        }
        if(Step_u==Step_Por){
            MatAdd(K, dofsU, dofsPor, K_UPor);
        }
    }
}

/// @brief Assemble the pressure part of the tangent stiffness matrix and residual force vector
/// @param f residual force vector
/// @param K Tangent matrix
void PoroElasticFlow::Assemble_P(Vec &f, Mat &K){
    size_t ipcount = mesh->ElementGroups[ElemGroupIndex_p].BaseElem->ipcount;   //number of integration points
    size_t nNodes_u = mesh->ElementGroups[ElemGroupIndex_u].NNodes_per_elem;        //number of nodes per displacement element
    size_t nNodes_p = mesh->ElementGroups[ElemGroupIndex_p].NNodes_per_elem;//number of nodes per pressure element
    size_t nNodes_por =  mesh->ElementGroups[ElemGroupIndex_Por].NNodes_per_elem;//number of nodes per pressure element

    std::vector<double> w(ipcount); //integration weights

    std::vector<Eigen::RowVectorXd> Nu(ipcount); for (size_t ip=0; ip<ipcount;  ip++) Nu[ip].resize(nNodes_u);  //displacement shape functions
    std::vector<Eigen::MatrixXd> Gu(ipcount); for (size_t ip=0; ip<ipcount;  ip++) Gu[ip].resize(dim, nNodes_u);  //displacement shape function gradients
    Eigen::MatrixXd B(4, 2*nNodes_u);   //stress to strain mapping matrix

    std::vector<Eigen::RowVectorXd> Np(ipcount); for (size_t ip=0; ip<ipcount;  ip++) Np[ip].resize(nNodes_p); //pressure shape functions
    std::vector<Eigen::MatrixXd> Gp(ipcount); for (size_t ip=0; ip<ipcount;  ip++) Gp[ip].resize(2, nNodes_p); //pressure shape function gradients

    std::vector<Eigen::RowVectorXd> Npor(ipcount); for (size_t ip=0; ip<ipcount;  ip++) Npor[ip].resize(nNodes_por); //pressure shape functions
    std::vector<Eigen::MatrixXd> Gpor(ipcount); for (size_t ip=0; ip<ipcount;  ip++) Gpor[ip].resize(dim, nNodes_por); //pressure shape function gradients

    std::vector<size_t> El_u(nNodes_u), El_p(nNodes_p), El_por(nNodes_por); //nodes contained within this element

    std::vector<PetscInt> dofsU(2*nNodes_u);        //displacement degree of freedom indices
    std::vector<PetscInt> dofsP(nNodes_p);  //phase field degree of freedom indices
    std::vector<PetscInt> dofsPor(nNodes_por);

    Eigen::VectorXd P(nNodes_p), POLD(nNodes_p), dU(2*nNodes_u), Por(nNodes_por), dPor(nNodes_por);  //current phasefield parameter and phasefield time derivative

    Eigen::VectorXd F_P(nNodes_p);    //element force vector
    Eigen::MatrixXd K_PP(nNodes_p, nNodes_p);   //tangential matrix
    Eigen::MatrixXd K_PU(nNodes_p, 2*nNodes_u);   //tangential matrix
    Eigen::MatrixXd K_PPor(nNodes_p, nNodes_por);

    Eigen::VectorXd WLumped(nNodes_p);

    double dXdt = physics->timeScheme->du_dt;

    for (size_t el = 0; el < mesh->ElementGroups[ElemGroupIndex_p].NElems; el++){   //loop over all elements

        //get shape functions and gradients
        mesh->getShapeGrads(ElemGroupIndex_u, el, El_u, Nu, Gu, w);
        mesh->getShapeGrads(ElemGroupIndex_p, el, El_p, Np, Gp, w);
        mesh->getShapeGrads(ElemGroupIndex_Por, el, El_por, Npor, Gpor, w);

        //obtain degrees of freedom and state vectors
        dofs->getDofForNodes(El_u, dofTypes_u, dofsU);
        dofs->getDofForNodes(El_p, dofType_p, dofsP);
        dofs->getDofForNodes(El_por, dofType_por, dofsPor);

        physics->StateVectors[Step_p].GetValues(dofsP, P);
        physics->StateVectorsOld[Step_p].GetValues(dofsP, POLD);
        physics->dStateVectors[Step_u].GetValues(dofsU, dU);
        physics->StateVectors[Step_Por].GetValues(dofsPor, Por);
        physics->dStateVectors[Step_Por].GetValues(dofsPor, dPor);

        //zero matrices before assembly
        F_P.setZero();
        K_PP.setZero();
        K_PU.setZero();
        K_PPor.setZero();
        WLumped.setZero();

        for (size_t ip = 0; ip < ipcount; ip++){
            double p=Np[ip]*P;
            double dSw, ddSw;
            double Sw = PoroRelations->GetSaturation(p ,dSw, ddSw);

            double porosity;
            porosity = Npor[ip]*Por;

            double Biot, dBiot_dPoros;
            Biot = PoroRelations->GetBiotCoefficient(porosity, dBiot_dPoros);

            //special matrices
            B.setZero();
            B(0,Eigen::seq(0,nNodes_u-1)) = Gu[ip](0, Eigen::indexing::all); B(3,Eigen::seq(0,nNodes_u-1)) = Gu[ip](1, Eigen::indexing::all);
            B(1,Eigen::seq(nNodes_u,2*nNodes_u-1)) = Gu[ip](1, Eigen::indexing::all); B(3,Eigen::seq(nNodes_u,2*nNodes_u-1)) = Gu[ip](0, Eigen::indexing::all);

            //capacity (done via lumped integration)

            //diffusion
            double k_rel, dk_rel_dp, dk_rel_dpor;
            k_rel = PoroRelations->GetRelativePermeability(p, porosity, dk_rel_dp, dk_rel_dpor); 

            Eigen::Vector2d gradP = Gp[ip]*P;

            F_P     += w[ip]*perm0*k_rel*Gp[ip].transpose()*(gradP-Fluid->Density*g);
            K_PP    += w[ip]*perm0*Gp[ip].transpose()*(k_rel*Gp[ip] + dk_rel_dp*(gradP-Fluid->Density*g)*Np[ip]);
            K_PPor  += w[ip]*perm0*dk_rel_dpor*Gp[ip].transpose()*(gradP-Fluid->Density*g)*Npor[ip];

            WLumped += w[ip]*Np[ip];

            //compression
            // F_P += w[ip]*Biot*Sw*Np[ip].transpose()*(i.transpose()*B*dU);
            // K_PU+= w[ip]*Biot*Sw*dXdt*Np[ip].transpose()*i.transpose()*B;
            // K_PP+= w[ip]*Biot*dSw*Np[ip].transpose()*(i.transpose()*B*dU)*Np[ip];
            // K_PPor+= w[ip]*dBiot_dPoros*Sw*Np[ip].transpose()*(i.transpose()*B*dU)*Npor[ip];
        }

        for (size_t i = 0; i < nNodes_p; i++){
            double p=P(i);
            double dSw, ddSw;
            double Sw = PoroRelations->GetSaturation(p ,dSw, ddSw);

            double porosity;
            porosity = Por(i);

            double Biot, dBiot_dPoros;
            Biot = PoroRelations->GetBiotCoefficient(porosity, dBiot_dPoros);

            //capacity STILL TO ADD dPor/dt TERMS
            double M_wwInv      = porosity*Sw/Fluid->Bulk  + porosity*dSw + (Biot-porosity)/Solid->Bulk*(Sw*Sw+p*Sw*dSw);
            double dM_wwInv_dp  = porosity*dSw/Fluid->Bulk + porosity*ddSw+ (Biot-porosity)/Solid->Bulk*(2*Sw*dSw+Sw*dSw+p*dSw*dSw+p*Sw*ddSw);
            double dM_wwInv_dPor= Sw/Fluid->Bulk           + dSw          + (dBiot_dPoros-1.0)/Solid->Bulk*(Sw*Sw+p*Sw*dSw);

            M_wwInv += 1.0e-0/Fluid->Bulk; //to avoid singularities

            F_P(i)   += WLumped(i)*M_wwInv*(P(i)-POLD(i))/physics->timeScheme->dt;
            K_PP(i,i)+= WLumped(i)*(M_wwInv+dM_wwInv_dp*(P(i)-POLD(i)))/physics->timeScheme->dt;
            K_PPor(i,i)   += WLumped(i)*dM_wwInv_dPor*(P(i)-POLD(i))/physics->timeScheme->dt;
        }
        

        VecAdd(f, dofsP, F_P);
        MatAdd(K, dofsP, dofsP, K_PP);
        if(Step_u==Step_p){
            MatAdd(K, dofsP, dofsU, K_PU);
        }
        if(Step_p==Step_Por){
            MatAdd(K, dofsP, dofsPor, K_PPor);
        }
    }
}

/// @brief Save integration-point specific values to output files (for later post-processing)
/// @param SaveLoc input: location of the variables to save (ip/nodes)
/// @param DataName input: name of parameters to save (not necesarily coming from this model)
/// @param ElemGroup input: element group to save outputs for
/// @param Data in/outputs: object to save data into
/// @return output: has this saved any data?
bool PoroElasticFlow::SaveData(std::string SaveLoc, std::string DataName, size_t ElemGroup, std::vector<std::vector<double>>& Data){
    if (SaveLoc=="Nodes" && DataName == "Sw" && ElemGroup == ElemGroupIndex_p){
        size_t nNodes_p = mesh->ElementGroups[ElemGroupIndex_p].NNodes_per_elem;//number of nodes per pressure element

        std::vector<Eigen::RowVectorXd> NExport(mesh->ElementGroups[ElemGroupIndex_p].BaseElem->NExport.size()); 
        for (size_t i = 0; i < NExport.size(); i++) NExport[i].resize(nNodes_p);

        std::vector<size_t> El_p(nNodes_p); //nodes contained within this element
        std::vector<PetscInt> dofsP(nNodes_p);  //phase field degree of freedom indices

        Eigen::VectorXd P(nNodes_p);  //current phasefield parameter and phasefield time derivative

        for (size_t i = 0; i < mesh->ElementGroups[ElemGroupIndex_p].NElems; i++){
            mesh->getExportShape(ElemGroupIndex_p, i, El_p, NExport);

            mesh->GetNodesForElem(El_p, ElemGroupIndex_p, i);
            physics->dofspace->getDofForNodes(El_p, dofType_p, dofsP);
            physics->StateVectors[Step_p].GetValues(dofsP, P);
            for (size_t j = 0; j < NExport.size(); j++){
                double PNodal = NExport[j]*P;
                double Sw, Unused, Unused2;
                Sw = PoroRelations->GetSaturation(PNodal, Unused, Unused2);
                Data[i][j] = Sw;
            }
        }
        return true;
    }


    return false;
}