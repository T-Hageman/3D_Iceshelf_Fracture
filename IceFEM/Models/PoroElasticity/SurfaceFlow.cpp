#include "SurfaceFlow.h"
#include "../../Physics/physics.h"

/// @brief Registers the model into the model creator
void Register_SurfaceFlow(){
    ModelNames.push_back("PoroElasticity/SurfaceFlow");
    ModelCreators.push_back(New_SurfaceFlow);
}

/// @brief Creates a new phasefield model
/// @param My_Physics input: physics object
/// @param MyNameIn input: name of this model, from where to use input properties
/// @return pointer to the newly created model
BaseModel* New_SurfaceFlow(Physics& My_Physics, std::string MyNameIn){
    return new SurfaceFlow(My_Physics, MyNameIn);
}

/// @brief Initializer, forwards to baseModel
/// @param My_Physics //input: physics object, reference copied into model
/// @param MyName   //name of this model, from where to use input properties
SurfaceFlow::SurfaceFlow(Physics& My_Physics, std::string MyName): BaseModel(My_Physics, MyName){
    ModelName = "PoroElasticity/SurfaceFlow";
}

SurfaceFlow::~SurfaceFlow(){

}

/// @brief Initialize this model from scratch
/// @param inputs input: JSON object representing the input file
void SurfaceFlow::init(inputData& inputs){
    Setup(inputs);

    std::vector<size_t> UniqueNodes_p = mesh->ElementGroups[ElemGroupIndex_p].GetUniqueNodes();
    dofs->AddDofs(UniqueNodes_p, dofType_p);

    std::vector<size_t> UniqueNodes_q = mesh->ElementGroups[ElemGroupIndex_q].GetUniqueNodes();
    dofs->AddDofs(UniqueNodes_q, dofType_q);    
}

/// @brief Loads model from a previous restart savefile
/// @param inputs input: JSON object representing the input file
/// @param data  input: restart data from where to load variables
void SurfaceFlow::load(inputData& inputs, SaveDataFile& data){
    Setup(inputs);
}

/// @brief Save model to a restart file
/// @param data input: pointer to object in which to save restart data
void SurfaceFlow::save(SaveDataFile& data){

}

/// @brief Performs set-up of this model based on input file
/// @param inputs input: Input json data file
void SurfaceFlow::Setup(inputData& inputs){

    //get indices for relevant element groups
    std::string ElemGroupName;
    inputs.GetRequired(ElemGroupName, {"Models", MyName, "ElementGroup_p"});
    ElemGroupIndex_p = mesh->GetElementGroupIdx(ElemGroupName);

    inputs.GetRequired(ElemGroupName, {"Models", MyName, "ElementGroup_q"});
    ElemGroupIndex_q = mesh->GetElementGroupIdx(ElemGroupName);

    inputs.GetRequired(ElemGroupName, {"Models", MyName, "ElementGroup_u"});
    ElemGroupIndex_u = mesh->GetElementGroupIdx(ElemGroupName);

    //get relevant degree of freedmo steps and indices
    dofs->getDofTypesSteps(DofNames_p, dofType_p, Step_p);
    dofs->getDofTypesSteps(DofName_q, dofType_q, Step_p);
    std::vector<size_t> usteps(2);
    dofs->getDofTypesSteps(DofNames_u, dofTypes_u, usteps);
    Step_u = usteps[0];

    //material parameters
    std::string FluidMatName;
    inputs.GetRequired(FluidMatName, {"Models", MyName, "Fluid"});
    Fluid = new FluidMaterial(inputs, FluidMatName);
}

/// @brief Assemble the tangent stiffness matrix and residual force vector
/// @param K Tangent matrix
/// @param f residual force vector
/// @param cons constraints applied by this model [none]
/// @param step input: Step for which to assemble the tangential matrix
void SurfaceFlow::Assemble(Mat& K, Vec& f, Constrainer* cons, size_t step){
    if (step == Step_u){
        size_t ipcount = mesh->ElementGroups[ElemGroupIndex_p].BaseElem->ipcount;   //number of integration points
        size_t nNodes_p = mesh->ElementGroups[ElemGroupIndex_p].NNodes_per_elem;//number of nodes per pressure element
        size_t nNodes_u = mesh->ElementGroups[ElemGroupIndex_u].NNodes_per_elem;//number of nodes per pressure element

        std::vector<double> w(ipcount); //integration weights

        std::vector<Eigen::RowVectorXd> Np(ipcount); for (size_t ip=0; ip<ipcount;  ip++) Np[ip].resize(nNodes_p); //pressure shape functions
        std::vector<Eigen::MatrixXd> Gp(ipcount); for (size_t ip=0; ip<ipcount;  ip++) Gp[ip].resize(1, nNodes_p); //pressure shape function gradients

        std::vector<Eigen::RowVectorXd> Nu(ipcount); for (size_t ip=0; ip<ipcount;  ip++) Nu[ip].resize(nNodes_u); //pressure shape functions
        std::vector<Eigen::MatrixXd> Gu(ipcount); for (size_t ip=0; ip<ipcount;  ip++) Gu[ip].resize(1, nNodes_u); //pressure shape function gradients

        std::vector<size_t> El_p(nNodes_p), El_u(nNodes_u); //nodes contained within this element
        std::vector<PetscInt> dofsP(nNodes_p), dofsU(2*nNodes_u);  //phase field degree of freedom indices
        Eigen::VectorXd P(nNodes_p), X(nNodes_p), Y(nNodes_p);

        Eigen::MatrixXd N_uu(2, 2*nNodes_u);
        Eigen::Vector2d normal_vec;

        Eigen::VectorXd F_U(2*nNodes_u);    //element force vector
        Eigen::MatrixXd K_UP(2*nNodes_u, nNodes_p);  


        for (size_t el = 0; el < mesh->ElementGroups[ElemGroupIndex_p].NElems; el++){   //loop over all elements
            //get shape functions and gradients
            mesh->getShapeGrads(ElemGroupIndex_p, el, El_p, Np, Gp, w);
            mesh->getShapeGrads(ElemGroupIndex_u, el, El_u, Nu, Gu, w);

            //obtain degrees of freedom and state vectors
            dofs->getDofForNodes(El_p, dofType_p, dofsP);
            dofs->getDofForNodes(El_u, dofTypes_u, dofsU);

            mesh->GetCoordsForNodes(X, Y, El_p);

            physics->StateVectors[Step_p].GetValues(dofsP, P);

            //zero matrices before assembly
            F_U.setZero();
            K_UP.setZero();

            for (size_t ip = 0; ip < ipcount; ip++){
                double hw = 1.0/Fluid->Density/g*Np[ip]*P;
                double dh_dp = 1.0/Fluid->Density/g;
                if (hw<0.0){
                    hw = 0.0;
                    dh_dp = 0.0;
                }

                N_uu.setZero();
                N_uu(0,Eigen::seq(0,nNodes_u-1)) = Nu[ip];
                N_uu(1,Eigen::seq(nNodes_u,2*nNodes_u-1)) = Nu[ip];

                Eigen::VectorXd gx(1), gy(1);
                gx = Gp[ip]*X;
                gy = Gp[ip]*Y;
                normal_vec(0) = gy(0); normal_vec(1) = -gx(0); normal_vec.normalize();
                if (normal_vec(1)<0.0) normal_vec=-normal_vec;

                Eigen::Vector2d F_Ext = -normal_vec*g*Fluid->Density*hw;

               F_U += -w[ip]*N_uu.transpose()*F_Ext;
               K_UP += -w[ip]*N_uu.transpose()*-1.0*normal_vec*g*Fluid->Density*dh_dp*Np[ip];
            }

            VecAdd(f, dofsU, F_U);
            if (Step_u==Step_p) MatAdd(K, dofsU, dofsP, K_UP);
        }
    }
    if (step == Step_p){
        size_t ipcount = mesh->ElementGroups[ElemGroupIndex_p].BaseElem->ipcount;   //number of integration points
        size_t nNodes_p = mesh->ElementGroups[ElemGroupIndex_p].NNodes_per_elem;//number of nodes per pressure element
        size_t nNodes_q = mesh->ElementGroups[ElemGroupIndex_q].NNodes_per_elem;
    
        std::vector<double> w(ipcount); //integration weights

        std::vector<Eigen::RowVectorXd> Np(ipcount); for (size_t ip=0; ip<ipcount;  ip++) Np[ip].resize(nNodes_p); //pressure shape functions
        std::vector<Eigen::MatrixXd> Gp(ipcount); for (size_t ip=0; ip<ipcount;  ip++) Gp[ip].resize(1, nNodes_p); //pressure shape function gradients

        std::vector<Eigen::RowVectorXd> Nq(ipcount); for (size_t ip=0; ip<ipcount;  ip++) Nq[ip].resize(nNodes_q); //pressure shape functions
        std::vector<Eigen::MatrixXd> Gq(ipcount); for (size_t ip=0; ip<ipcount;  ip++) Gq[ip].resize(1, nNodes_q); //pressure shape function gradients

        Eigen::VectorXd XNodes(nNodes_q), YNodes(nNodes_q);


        std::vector<size_t> El_p(nNodes_p), El_q(nNodes_q); //nodes contained within this element

        std::vector<PetscInt> dofsP(nNodes_p), dofsQ(nNodes_q);  //phase field degree of freedom indices

        Eigen::VectorXd P(nNodes_p), dP(nNodes_p), POld(nNodes_p), Q(nNodes_q), QOld(nNodes_q);  

        Eigen::VectorXd F_P(nNodes_p), F_Q(nNodes_q);    //element force vector
        Eigen::MatrixXd K_PP(nNodes_p, nNodes_p);  
        Eigen::MatrixXd K_PQ(nNodes_p, nNodes_q);
        Eigen::MatrixXd K_QP(nNodes_q, nNodes_p);
        Eigen::MatrixXd K_QQ(nNodes_q, nNodes_q); 


        Eigen::VectorXd WLumped_p(nNodes_p), WLumped_q(nNodes_q);

        double dXdt = physics->timeScheme->du_dt;

        for (size_t el = 0; el < mesh->ElementGroups[ElemGroupIndex_p].NElems; el++){   //loop over all elements

            //get shape functions and gradients
            mesh->getShapeGrads(ElemGroupIndex_p, el, El_p, Np, Gp, w);
            mesh->getShapeGrads(ElemGroupIndex_q, el, El_q, Nq, Gq, w);
            mesh->GetCoordsForNodes(XNodes, YNodes, El_q);

            //obtain degrees of freedom and state vectors
            dofs->getDofForNodes(El_p, dofType_p, dofsP);
            dofs->getDofForNodes(El_q, dofType_q, dofsQ);

            physics->StateVectors[Step_p].GetValues(dofsP, P);
            physics->StateVectors[Step_p].GetValues(dofsQ, Q);
            physics->dStateVectors[Step_p].GetValues(dofsP, dP);
            physics->StateVectorsOld[Step_p].GetValues(dofsP, POld);
            physics->StateVectorsOld[Step_p].GetValues(dofsQ, QOld);

            //zero matrices before assembly
            F_P.setZero();
            F_Q.setZero();
            K_PP.setZero();
            K_PQ.setZero();
            K_QP.setZero();
            K_QQ.setZero();

            WLumped_p.setZero();
            WLumped_q.setZero();


            for (size_t ip = 0; ip < ipcount; ip++){
                double hw = 1.0/Fluid->Density/g*Np[ip]*P;
                double hwOld = 1.0/Fluid->Density/g*Np[ip]*POld;
                double dh_dp = 1.0/Fluid->Density/g;
                if (hwOld<0.0){
                    hwOld = 0.0;
                }
                if (hw<0.0){
                    hw = 0.0;
                    dh_dp = 0.0;
                }
                //fluid flux capacity done via lumped int

                //pressure driving force
                if (hw>0.1){
                    F_Q += w[ip] * g * hw/(g*Fluid->Density) * Nq[ip].transpose()*Gp[ip]*P;
                    K_QP+= w[ip] * g * hw/(g*Fluid->Density) * Nq[ip].transpose()*Gp[ip] + w[ip] * g * dh_dp/(g*Fluid->Density) * Nq[ip].transpose()*(Gp[ip]*P)*Np[ip];
                } else {
                    F_Q += w[ip] * g * 0.1/(g*Fluid->Density) * Nq[ip].transpose()*Gp[ip]*P;
                    K_QP+= w[ip] * g * 0.1/(g*Fluid->Density) * Nq[ip].transpose()*Gp[ip];
                }

                //slope driving force
                F_Q += w[ip] * g * hw * Nq[ip].transpose()*Gq[ip]*YNodes;
                K_QP+= w[ip] * g * dh_dp * Nq[ip].transpose()*(Gq[ip]*YNodes)*Np[ip];

                //inertia/capacity term
                //F_Q += w[ip] * Nq[ip].transpose() * Nq[ip]*(Q*(100.0+0.0*hw) - QOld*(100.0+0.0*hwOld))/physics->timeScheme->dt;
                //K_QQ += w[ip] * Nq[ip].transpose() * Nq[ip] * (100.0+0*hw)/physics->timeScheme->dt;
                //K_QP += w[ip] * Nq[ip].transpose() * Np[ip]* dh_dp * (Nq[ip]*Q)/physics->timeScheme->dt;

                //mass conservation
                F_P += -w[ip]*Gp[ip].transpose()*Nq[ip]*Q;
                K_PQ += -w[ip]*Gp[ip].transpose()*Nq[ip];

                //lumped integration weights
                WLumped_p += w[ip]*Np[ip];
                WLumped_q += w[ip]*Nq[ip];
            }

            for (size_t i = 0; i < nNodes_p; i++){

                //capacity fluid flux
                double hw = 1.0/Fluid->Density/g*P(i);
                double hwOld = 1.0/Fluid->Density/g*POld(i);
                double dh_dp = 1.0/Fluid->Density/g;
                if (hwOld<0){
                    hwOld = 0;
                }
                if (hw<0.0){
                    if (hw<-0.0){
                        dh_dp = 0.0;
                    } else {
                        dh_dp = 0.5*dh_dp;
                    }
                    hw = 0.0;
                }

                //capacity height changes
                F_P(i)      += WLumped_p(i)*(hw-hwOld)/physics->timeScheme->dt;
                K_PP(i,i)   += WLumped_p(i)*(dh_dp+2.5e-7)/physics->timeScheme->dt;
            }

            for (size_t i = 0; i < nNodes_q; i++){
                //basal friction (proper relation would be of the form R*rho*g*|q/h|*(q/h) / (h^2)  )
                double basalFric = 1.0e0;
                double tb = Fluid->Density * g * basalFric * Q(i);
                double tb_dq = Fluid->Density * g * basalFric;

                F_Q(i)   += WLumped_q(i)*tb/Fluid->Density;
                K_QQ(i,i)+= WLumped_q(i)*tb_dq/Fluid->Density;
            }

            VecAdd(f, dofsP, F_P);
            VecAdd(f, dofsQ, F_Q);
            MatAdd(K, dofsP, dofsP, K_PP);
            MatAdd(K, dofsP, dofsQ, K_PQ);
            MatAdd(K, dofsQ, dofsP, K_QP);
            MatAdd(K, dofsQ, dofsQ, K_QQ);
        }
    }
}

/// @brief Save integration-point specific values to output files (for later post-processing)
/// @param SaveLoc input: location of the variables to save (ip/nodes)
/// @param DataName input: name of parameters to save (not necesarily coming from this model)
/// @param ElemGroup input: element group to save outputs for
/// @param Data in/outputs: object to save data into
/// @return output: has this saved any data?
bool SurfaceFlow::SaveData(std::string SaveLoc, std::string DataName, size_t ElemGroup, std::vector<std::vector<double>>& Data){
    if (SaveLoc=="Nodes" && DataName == "hw"){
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
                double hw = PNodal/Fluid->Density/g;
                Data[i][j] = std::max(0.0, hw);
            }
        }
        return true;
    }
    return false;
}