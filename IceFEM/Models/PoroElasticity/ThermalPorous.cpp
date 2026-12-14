#include "ThermalPorous.h"
#include "../../Physics/physics.h"

/// @brief Registers the model into the model creator
void Register_ThermalPorous(){
    ModelNames.push_back("PoroElasticity/ThermalPorous");
    ModelCreators.push_back(New_ThermalPorous);
}

/// @brief Creates a new phasefield model
/// @param My_Physics input: physics object
/// @param MyNameIn input: name of this model, from where to use input properties
/// @return pointer to the newly created model
BaseModel* New_ThermalPorous(Physics& My_Physics, std::string MyNameIn){
    return new ThermalPorous(My_Physics, MyNameIn);
}

/// @brief Initializer, forwards to baseModel
/// @param My_Physics //input: physics object, reference copied into model
/// @param MyName   //name of this model, from where to use input properties
ThermalPorous::ThermalPorous(Physics& My_Physics, std::string MyName): BaseModel(My_Physics, MyName){
    ModelName = "PoroElasticity/ThermalPorous";
}

ThermalPorous::~ThermalPorous(){

}

/// @brief Initialize this model from scratch
/// @param inputs input: JSON object representing the input file
void ThermalPorous::init(inputData& inputs){
    Setup(inputs);

    std::vector<size_t> UniqueNodes_T = mesh->ElementGroups[ElemGroupIndex_T].GetUniqueNodes();
    dofs->AddDofs(UniqueNodes_T, dofType_T);

    std::vector<size_t> UniqueNodes_p = mesh->ElementGroups[ElemGroupIndex_p].GetUniqueNodes();
    dofs->AddDofs(UniqueNodes_p, dofType_p);

    if (porosModel==DOFPorosity){
        std::vector<size_t> UniqueNodes_por = mesh->ElementGroups[ElemGroupIndex_Por].GetUniqueNodes();
        dofs->AddDofs(UniqueNodes_por, dofType_Por);
    }
}

/// @brief Loads model from a previous restart savefile
/// @param inputs input: JSON object representing the input file
/// @param data  input: restart data from where to load variables
void ThermalPorous::load(inputData& inputs, SaveDataFile& data){
    Setup(inputs);
}

/// @brief Save model to a restart file
/// @param data input: pointer to object in which to save restart data
void ThermalPorous::save(SaveDataFile& data){

}

/// @brief Performs set-up of this model based on input file
/// @param inputs input: Input json data file
void ThermalPorous::Setup(inputData& inputs){

    //get indices for relevant element groups
    std::string ElemGroupName;
    inputs.GetRequired(ElemGroupName, {"Models", MyName, "ElementGroup_p"});
    ElemGroupIndex_p = mesh->GetElementGroupIdx(ElemGroupName);

    inputs.GetRequired(ElemGroupName, {"Models", MyName, "ElementGroup_T"});
    ElemGroupIndex_T = mesh->GetElementGroupIdx(ElemGroupName);

    //get relevant degree of freedmo steps and indices
    dofs->getDofTypesSteps(DofNames_p, dofType_p, Step_p);
    dofs->getDofTypesSteps(DofNames_T, dofType_T, Step_T);

    //material parameters
    inputs.GetRequired(SolidMatName, {"Models", MyName, "Material"});
    inputs.GetRequired(FluidMatName, {"Models", MyName, "Fluid"});

    inputs.GetRequired(density_w, {"properties", FluidMatName, "Density"});
    inputs.GetRequired(density_s, {"properties", SolidMatName, "Density"});

    inputs.GetRequired(cp_w, {"properties", FluidMatName, "Cp"});
    inputs.GetRequired(cp_s, {"properties", SolidMatName, "Cp"});

    inputs.GetRequired(conduct_w, {"properties", FluidMatName, "Conductivity"});
    inputs.GetRequired(conduct_s, {"properties", SolidMatName, "Conductivity"});

    PoroRelations = new PoroElasticRelations(inputs);

    std::string PorosModelName;
    inputs.GetRequired(PorosModelName, {"properties", "Porosity", "PorosityModel"});
    if (PorosityModels.count(PorosModelName)){
        porosModel = PorosityModels[PorosModelName];
    } else {
        throw std::invalid_argument("Porosity model type "+PorosModelName+" not defined,");
    }

    inputs.GetRequired(poros, {"properties", "Porosity", "poros"});

    if (porosModel==DOFPorosity){
        inputs.GetRequired(ElemGroupName, {"Models", MyName, "ElementGroup_poros"});
        ElemGroupIndex_Por = mesh->GetElementGroupIdx(ElemGroupName);
        dofs->getDofTypesSteps(DofName_Por, dofType_Por, Step_Por);
    }
}

/// @brief Assemble the tangent stiffness matrix and residual force vector
/// @param K Tangent matrix
/// @param f residual force vector
/// @param cons constraints applied by this model [none]
/// @param step input: Step for which to assemble the tangential matrix
void ThermalPorous::Assemble(Mat& K, Vec& f, Constrainer* cons, size_t step){
    if (step == Step_T){
        size_t ipcount = mesh->ElementGroups[ElemGroupIndex_p].BaseElem->ipcount;   //number of integration points
        size_t nNodes_T = mesh->ElementGroups[ElemGroupIndex_T].NNodes_per_elem;        //number of nodes per Temperature element
        size_t nNodes_p = mesh->ElementGroups[ElemGroupIndex_p].NNodes_per_elem;//number of nodes per pressure element
        size_t nNodes_por = mesh->ElementGroups[ElemGroupIndex_Por].NNodes_per_elem;//number of nodes per pressure element
    
        std::vector<double> w(ipcount); //integration weights

        std::vector<Eigen::RowVectorXd> NT(ipcount); for (size_t ip=0; ip<ipcount;  ip++) NT[ip].resize(nNodes_T);  //displacement shape functions
        std::vector<Eigen::MatrixXd> GT(ipcount); for (size_t ip=0; ip<ipcount;  ip++) GT[ip].resize(2, nNodes_T);  //displacement shape function gradients

        std::vector<Eigen::RowVectorXd> Np(ipcount); for (size_t ip=0; ip<ipcount;  ip++) Np[ip].resize(nNodes_p); //pressure shape functions
        std::vector<Eigen::MatrixXd> Gp(ipcount); for (size_t ip=0; ip<ipcount;  ip++) Gp[ip].resize(2, nNodes_p); //pressure shape function gradients

        std::vector<Eigen::RowVectorXd> Npor(ipcount); for (size_t ip=0; ip<ipcount;  ip++) Npor[ip].resize(nNodes_p); //pressure shape functions
        std::vector<Eigen::MatrixXd> Gpor(ipcount); for (size_t ip=0; ip<ipcount;  ip++) Gpor[ip].resize(2, nNodes_p); //pressure shape function gradients

        std::vector<size_t> El_T(nNodes_T), El_p(nNodes_p), El_por(nNodes_por); //nodes contained within this element

        std::vector<PetscInt> dofsT(nNodes_T);        //displacement degree of freedom indices
        std::vector<PetscInt> dofsP(nNodes_p);  //phase field degree of freedom indices
        std::vector<PetscInt> dofsPor(nNodes_por);

        Eigen::VectorXd P(nNodes_p), T(nNodes_T), dT(nNodes_T), Por(nNodes_por), TOLD(nNodes_T);  

        Eigen::VectorXd F_T(nNodes_T);    //element force vector
        Eigen::MatrixXd K_TT(nNodes_T, nNodes_T);   //tangential matrix, displacement/displacement component
        Eigen::MatrixXd K_TP(nNodes_T, nNodes_p);   //tangential matrix, displacement/displacement component
        Eigen::MatrixXd K_TPor(nNodes_T, nNodes_por);

        Eigen::VectorXd WLumped(nNodes_T);

        double dXdt = physics->timeScheme->du_dt;

        for (size_t el = 0; el < mesh->ElementGroups[ElemGroupIndex_T].NElems; el++){   //loop over all elements

            //get shape functions and gradients
            mesh->getShapeGrads(ElemGroupIndex_T, el, El_T, NT, GT, w);
            mesh->getShapeGrads(ElemGroupIndex_p, el, El_p, Np, Gp, w);

            //obtain degrees of freedom and state vectors
            dofs->getDofForNodes(El_T, dofType_T, dofsT);
            dofs->getDofForNodes(El_p, dofType_p, dofsP);

            physics->StateVectors[Step_p].GetValues(dofsP, P);
            physics->StateVectors[Step_T].GetValues(dofsT, T);
            physics->dStateVectors[Step_T].GetValues(dofsT, dT);
            physics->StateVectorsOld[Step_T].GetValues(dofsT, TOLD);

            if (porosModel==DOFPorosity){
                mesh->getShapeGrads(ElemGroupIndex_Por, el, El_por, Npor, Gpor, w);
                dofs->getDofForNodes(El_por, dofType_Por, dofsPor);
                physics->StateVectors[Step_Por].GetValues(dofsPor, Por);
                K_TPor.setZero();
            }

            //zero matrices before assembly
            F_T.setZero();
            K_TT.setZero();
            K_TP.setZero();
            WLumped.setZero();

            for (size_t ip = 0; ip < ipcount; ip++){
                double p=Np[ip]*P;
                double dSw, ddSw;
                double Sw = PoroRelations->GetSaturation(p ,dSw, ddSw);

                double porosity;
                if (porosModel==ConstantPorosity){
                    porosity = poros;
                }
                if (porosModel==DOFPorosity){
                    porosity = Npor[ip]*Por;
                }

                //capacity 
                // double cap = poros*Sw*cp_w*density_w + (1-poros)*cp_s*density_s;
                // double dcap_dp = poros*dSw*cp_w*density_w;

                // F_T  += w[ip]*cap*NT[ip].transpose()*NT[ip]*dT;
                // K_TT += w[ip]*cap*dXdt*NT[ip].transpose()*NT[ip];
                // K_TP += -w[ip]*dcap_dp*NT[ip].transpose()*(NT[ip]*dT)*Np[ip];

                //diffusion
                double cond = porosity*Sw*conduct_w + (1-porosity)*conduct_s;
                double dcond_dp = porosity*dSw*conduct_w;
                double dcond_dpor = Sw*conduct_w - conduct_s;

                F_T += w[ip]*cond*GT[ip].transpose()*GT[ip]*T;
                K_TT+= w[ip]*cond*GT[ip].transpose()*GT[ip];
                K_TP+= w[ip]*dcond_dp*GT[ip].transpose()*(GT[ip]*T)*Np[ip];
                if (porosModel==DOFPorosity){
                    K_TPor += w[ip]*dcond_dpor*GT[ip].transpose()*(GT[ip]*T)*Npor[ip];
                }

                WLumped += w[ip]*Np[ip];
            }

            for (size_t i = 0; i < nNodes_T; i++){
                double p=P(i);
                double dSw, ddSw;
                double Sw = PoroRelations->GetSaturation(p ,dSw, ddSw);

                double porosity;
                if (porosModel==ConstantPorosity){
                    porosity = poros;
                }
                if (porosModel==DOFPorosity){
                    porosity = Por[i];
                }

                double cap = porosity*Sw*cp_w*density_w + (1-porosity)*cp_s*density_s;
                double dcap_dp = porosity*dSw*cp_w*density_w;
                double dcap_dpor = Sw*cp_w*density_w -cp_s*density_s;

                F_T(i)   += WLumped(i)*cap*(T(i)-TOLD(i))/physics->timeScheme->dt;
                K_TT(i,i)+= WLumped(i)*cap/physics->timeScheme->dt;
                K_TP(i,i)+= WLumped(i)*dcap_dp*(T(i)-TOLD(i))/physics->timeScheme->dt;
                if (porosModel==DOFPorosity){
                    K_TPor(i,i)+= WLumped(i)*dcap_dpor*(T(i)-TOLD(i))/physics->timeScheme->dt;
                }
            }

            VecAdd(f, dofsT, F_T);
            MatAdd(K, dofsT, dofsT, K_TT);
            if(Step_T==Step_p){
                MatAdd(K, dofsT, dofsP, K_TP);
            }
            if (Step_T==Step_Por){
                MatAdd(K, dofsT, dofsPor, K_TPor);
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
bool ThermalPorous::SaveData(std::string SaveLoc, std::string DataName, size_t ElemGroup, std::vector<std::vector<double>>& Data){

    return false;
}