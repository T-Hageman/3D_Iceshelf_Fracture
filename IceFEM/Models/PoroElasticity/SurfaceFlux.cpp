#include "SurfaceFlux.h"
#include "../../Physics/physics.h"

/// @brief Registers the model into the model creator
void Register_SurfaceFlux(){
    ModelNames.push_back("PoroElasticity/SurfaceFlux");
    ModelCreators.push_back(New_SurfaceFlux);
}

/// @brief Creates a new phasefield model
/// @param My_Physics input: physics object
/// @param MyNameIn input: name of this model, from where to use input properties
/// @return pointer to the newly created model
BaseModel* New_SurfaceFlux(Physics& My_Physics, std::string MyNameIn){
    return new SurfaceFlux(My_Physics, MyNameIn);
}

/// @brief Initializer, forwards to baseModel
/// @param My_Physics //input: physics object, reference copied into model
/// @param MyName   //name of this model, from where to use input properties
SurfaceFlux::SurfaceFlux(Physics& My_Physics, std::string MyName): BaseModel(My_Physics, MyName){
    ModelName = "PoroElasticity/SurfaceFlux";
}

SurfaceFlux::~SurfaceFlux(){

}

/// @brief Initialize this model from scratch
/// @param inputs input: JSON object representing the input file
void SurfaceFlux::init(inputData& inputs){
    Setup(inputs);

    std::vector<size_t> UniqueNodes_p = mesh->ElementGroups[ElemGroupIndex_p].GetUniqueNodes();
    dofs->AddDofs(UniqueNodes_p, dofType_p); 
}

/// @brief Loads model from a previous restart savefile
/// @param inputs input: JSON object representing the input file
/// @param data  input: restart data from where to load variables
void SurfaceFlux::load(inputData& inputs, SaveDataFile& data){
    Setup(inputs);
}

/// @brief Save model to a restart file
/// @param data input: pointer to object in which to save restart data
void SurfaceFlux::save(SaveDataFile& data){

}

/// @brief Performs set-up of this model based on input file
/// @param inputs input: Input json data file
void SurfaceFlux::Setup(inputData& inputs){

    //get indices for relevant element groups
    std::string ElemGroupName;
    inputs.GetRequired(ElemGroupName, {"Models", MyName, "ElementGroup_p"});
    ElemGroupIndex_p = mesh->GetElementGroupIdx(ElemGroupName);

    //get relevant degree of freedmo steps and indices
    dofs->getDofTypesSteps(DofNames_p, dofType_p, Step_p);

    //material parameters
    inputs.GetRequired(FluidMatName, {"Models", MyName, "Fluid"});
    inputs.GetRequired(density_w, {"properties", FluidMatName, "Density"});

    inputs.GetRequired(q_in, {"Models", MyName, "Flux"});
    inputs.GetRequired(h_max, {"Models", MyName, "h_max"});

    h_current = 0.0;
    h_old = 0.0;
}

/// @brief Commits time dependent history variables (Energy history and plastic strains)
/// @param CommitType 
void SurfaceFlux::Commit(int CommitType){
    if (CommitType==CommitTypes::TIMEDEP_COMMIT_TYPE){
        MPI_Allreduce(MPI_IN_PLACE, &h_current, 1, MPI_DOUBLE, MPI_MAX, PETSC_COMM_WORLD);
        h_old = h_current;
    }
}

/// @brief Assemble the tangent stiffness matrix and residual force vector
/// @param K Tangent matrix
/// @param f residual force vector
/// @param cons constraints applied by this model [none]
/// @param step input: Step for which to assemble the tangential matrix
void SurfaceFlux::Assemble(Mat& K, Vec& f, Constrainer* cons, size_t step){
    if (step == Step_p){
        h_current = 0.0;

        double t = physics->time;

        size_t ipcount = mesh->ElementGroups[ElemGroupIndex_p].BaseElem->ipcount;   //number of integration points
        size_t nNodes_p = mesh->ElementGroups[ElemGroupIndex_p].NNodes_per_elem;//number of nodes per pressure element
    
        std::vector<double> w(ipcount); //integration weights

        std::vector<Eigen::RowVectorXd> Np(ipcount); for (size_t ip=0; ip<ipcount;  ip++) Np[ip].resize(nNodes_p); //pressure shape functions
        std::vector<Eigen::MatrixXd> Gp(ipcount); for (size_t ip=0; ip<ipcount;  ip++) Gp[ip].resize(1, nNodes_p); //pressure shape function gradients

        std::vector<size_t> El_p(nNodes_p); //nodes contained within this element

        std::vector<PetscInt> dofsP(nNodes_p);  //phase field degree of freedom indices

        Eigen::VectorXd P(nNodes_p);  

        Eigen::VectorXd F_P(nNodes_p);    //element force vector
        Eigen::MatrixXd K_PP(nNodes_p, nNodes_p);  

        double dXdt = physics->timeScheme->du_dt;

        for (size_t el = 0; el < mesh->ElementGroups[ElemGroupIndex_p].NElems; el++){   //loop over all elements

            //get shape functions and gradients
            mesh->getShapeGrads(ElemGroupIndex_p, el, El_p, Np, Gp, w);

            //obtain degrees of freedom and state vectors
            dofs->getDofForNodes(El_p, dofType_p, dofsP);

            physics->StateVectors[Step_p].GetValues(dofsP, P);

            //zero matrices before assembly
            F_P.setZero();
            K_PP.setZero();

            for (size_t ip = 0; ip < ipcount; ip++){
                double hw = 1.0/density_w/g*Np[ip]*P;
                double dh_dp = 1.0/density_w/g;

                if (h_old<h_max && t<0){
                    F_P += -w[ip]*Np[ip].transpose()*q_in;
                }

                h_current = std::max(h_current, hw);
            }
            VecAdd(f, dofsP, F_P);
            MatAdd(K, dofsP, dofsP, K_PP);
        }
    }
}

/// @brief Save integration-point specific values to output files (for later post-processing)
/// @param SaveLoc input: location of the variables to save (ip/nodes)
/// @param DataName input: name of parameters to save (not necesarily coming from this model)
/// @param ElemGroup input: element group to save outputs for
/// @param Data in/outputs: object to save data into
/// @return output: has this saved any data?
bool SurfaceFlux::SaveData(std::string SaveLoc, std::string DataName, size_t ElemGroup, std::vector<std::vector<double>>& Data){

    return false;
}

size_t SurfaceFlux::hasTimeData(std::vector<std::string>& DataNames){
    size_t nData = 1;
    DataNames.resize(nData);     
    DataNames[0] = MyName+"/h_water";
    return nData;
}

void SurfaceFlux::GetTimeData(std::vector<double>& DataValues){
    size_t nData = 1;
    DataValues.resize(0);
    MPI_Allreduce(MPI_IN_PLACE, &h_current, 1, MPI_DOUBLE, MPI_MAX, PETSC_COMM_WORLD);
    DataValues.push_back(h_current);
}