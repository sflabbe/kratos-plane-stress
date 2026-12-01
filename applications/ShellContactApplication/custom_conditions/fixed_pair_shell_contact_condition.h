#pragma once

#include <algorithm>

#include "custom_conditions/paired_condition.h"
#include "custom_utilities/fixed_face_penalty.h"
#include "utilities/exact_mortar_segmentation_utility.h"
#include "geometries/triangle_3d_3.h"
#include "geometries/quadrilateral_3d_4.h"
#include "includes/variables.h"
#include "shell_contact_application_variables.h"

namespace Kratos
{
/** Fixed reference overlap, parallel shell faces, infinitesimal rotations.
 * First geometry: slave; second geometry: master. No search or multiplier DOFs.
 * A pointwise penalty law is integrated on Kratos mortar segmentation cells.
 */
template<std::size_t NS, std::size_t NM>
class FixedPairShellContactCondition final : public PairedCondition
{
public:
    KRATOS_CLASS_INTRUSIVE_POINTER_DEFINITION(FixedPairShellContactCondition);
    using BaseType = PairedCondition;
    using GeometryType = BaseType::GeometryType;
    using PropertiesPointerType = Properties::Pointer;
    using Sample = ShellContact::Sample<NS,NM>;
    using Assembly = ShellContact::Assembly<NS,NM>;
    static constexpr std::size_t LocalSize = 6*(NS+NM);

    FixedPairShellContactCondition() = default;
    FixedPairShellContactCondition(IndexType Id, GeometryType::Pointer pSlave,
        PropertiesPointerType pProperties, GeometryType::Pointer pMaster)
        : BaseType(Id, pSlave, pProperties, pMaster) {}

    Condition::Pointer Create(IndexType Id, GeometryType::Pointer pSlave,
        PropertiesPointerType pProperties, GeometryType::Pointer pMaster) const override
    {
        return Kratos::make_intrusive<FixedPairShellContactCondition>(Id,pSlave,pProperties,pMaster);
    }
    Condition::Pointer Create(IndexType, const NodesArrayType&, PropertiesPointerType) const override
    {
        KRATOS_ERROR << "FixedPairShellContactCondition requires two geometries via the pairing process.";
        return nullptr;
    }
    Condition::Pointer Create(IndexType, GeometryType::Pointer, PropertiesPointerType) const override
    {
        KRATOS_ERROR << "FixedPairShellContactCondition requires two geometries via the pairing process.";
        return nullptr;
    }

    Condition::Pointer Clone(IndexType, const NodesArrayType&) const override
    {
        KRATOS_ERROR << "Fixed-pair contact cannot be cloned with a single node array.";
        return nullptr;
    }

    void SetFaceOffsets(double SlaveOffset, double MasterOffset)
    {
        KRATOS_ERROR_IF(mInitialized) << "Cannot change initialized face offsets.";
        mSlaveOffset=SlaveOffset;
        mMasterOffset=MasterOffset;
    }

    int Check(const ProcessInfo&) const override
    {
        KRATOS_ERROR_IF(GetParentGeometry().PointsNumber()!=NS || GetPairedGeometry().PointsNumber()!=NM)
            << "Unexpected paired shell geometry.";
        KRATOS_ERROR_IF(!std::isfinite(mSlaveOffset)||!std::isfinite(mMasterOffset)||mSlaveOffset<=0||mMasterOffset<=0)
            << "Positive physical face offsets are required.";
        const auto& p=GetProperties();
        KRATOS_ERROR_IF_NOT(p.Has(INITIAL_PENALTY)) << "Missing INITIAL_PENALTY.";
        KRATOS_ERROR_IF_NOT(p.Has(FRICTION_COEFFICIENT)) << "Missing FRICTION_COEFFICIENT.";
        GetParameters().Check();
        for (std::size_t i=0;i<NS+NM;++i) {
            const auto& node=GetNodeAt(i);
            KRATOS_ERROR_IF_NOT(node.SolutionStepsDataHas(DISPLACEMENT) && node.SolutionStepsDataHas(ROTATION))
                << "Shell contact requires DISPLACEMENT and ROTATION.";
            for (const auto* p_variable : DofVariables()) {
                KRATOS_ERROR_IF_NOT(node.HasDofFor(*p_variable)) << "Missing shell DOF " << p_variable->Name();
            }
        }
        return 0;
    }

    void Initialize(const ProcessInfo& rInfo) override
    {
        Check(rInfo);
        if (mInitialized) return;
        // Construct reference-only temporary face geometries. They never enter the ModelPart.
        const auto& slave=GetParentGeometry();
        const auto& master=GetPairedGeometry();
        const auto nm=ReferenceNormal(master);
        const auto ns=ReferenceNormal(slave);
        KRATOS_ERROR_IF(ShellContact::dot(ns,nm)>-1.0+1e-10)
            << "Reference face normals must be opposed. Use facing shell orientations.";
        mNormal=nm;
        CheckPlanar(slave,ns); CheckPlanar(master,nm);
        const auto separation=ShellContact::dot(ShellContact::sub(ReferencePoint(slave[0]),ReferencePoint(master[0])),nm);
        KRATOS_ERROR_IF(separation<=0) << "Master normal must point towards the slave midsurface.";
        auto p_slave=MakePhysicalFace<NS>(slave,ShellContact::scale(-mSlaveOffset,nm));
        auto p_master=MakePhysicalFace<NM>(master,ShellContact::scale(mMasterOffset,nm));
        array_1d<double,3> normal, slave_normal;
        for (int i=0;i<3;++i) {normal[i]=nm[i];slave_normal[i]=-nm[i];}
        using Utility=ExactMortarIntegrationUtility<3,NS,false,NM>;
        // Order 4 integrates products of bilinear QUAD4 shape functions on affine faces.
        Utility integration(4);
        typename Utility::IntegrationPointsType gps;
        const bool has_overlap=integration.GetExactIntegration(*p_slave,slave_normal,*p_master,normal,gps);
        KRATOS_ERROR_IF(!has_overlap && !gps.empty()) << "Inconsistent segmentation output.";
        for (const auto& gp:gps) {
            GeometryType::CoordinatesArrayType xs, xm, local_m;
            p_slave->GlobalCoordinates(xs,gp.Coordinates());
            const double gap=separation-mSlaveOffset-mMasterOffset;
            for(int i=0;i<3;++i) xm[i]=xs[i]-gap*normal[i];
            p_master->PointLocalCoordinates(local_m,xm);
            Vector shape_s,shape_m;
            p_slave->ShapeFunctionsValues(shape_s,gp.Coordinates());
            p_master->ShapeFunctionsValues(shape_m,local_m);
            Sample sample;
            for(std::size_t i=0;i<NS;++i) sample.Ns[i]=shape_s[i];
            for(std::size_t i=0;i<NM;++i) sample.Nm[i]=shape_m[i];
            ShellContact::CheckShape(sample.Ns); ShellContact::CheckShape(sample.Nm);
            sample.weight=gp.Weight(); // Kratos already applied the segmentation cell Jacobian.
            sample.gap=gap;
            KRATOS_ERROR_IF(!std::isfinite(sample.weight)||sample.weight<=0) << "Invalid mortar weight.";
            mSamples.push_back(sample);
        }
        mHistory.resize(mSamples.size());
        mInitialized=true;
    }

    // Fixed normal/projection: intentionally do not invoke PairedCondition's moving normal updates.
    void InitializeSolutionStep(const ProcessInfo&) override {}
    void InitializeNonLinearIteration(const ProcessInfo&) override {}
    void FinalizeSolutionStep(const ProcessInfo&) override
    {
        const auto result=Evaluate();
        for(std::size_t i=0;i<mHistory.size();++i) mHistory[i]=result.trial[i].next;
    }

    void EquationIdVector(EquationIdVectorType& rResult,const ProcessInfo&) const override
    {
        rResult.resize(LocalSize);
        const auto vars=DofVariables();
        for(std::size_t i=0;i<NS+NM;++i)
            for(std::size_t d=0;d<6;++d) rResult[6*i+d]=GetNodeAt(i).GetDof(*vars[d]).EquationId();
    }
    void GetDofList(DofsVectorType& rDofs,const ProcessInfo&) const override
    {
        rDofs.resize(LocalSize);
        const auto vars=DofVariables();
        for(std::size_t i=0;i<NS+NM;++i)
            for(std::size_t d=0;d<6;++d) rDofs[6*i+d]=GetNodeAt(i).pGetDof(*vars[d]);
    }
    void GetValuesVector(Vector& rValues,int Step=0) const override
    {
        rValues.resize(LocalSize,false);
        const auto vars=DofVariables();
        for(std::size_t i=0;i<NS+NM;++i)
            for(std::size_t d=0;d<6;++d) rValues[6*i+d]=GetNodeAt(i).FastGetSolutionStepValue(*vars[d],Step);
    }
    void CalculateLocalSystem(Matrix& rLHS,Vector& rRHS,const ProcessInfo&) override
    {
        const auto a=Evaluate();
        FillLHS(rLHS,a); FillRHS(rRHS,a);
    }
    void CalculateLeftHandSide(Matrix& rLHS,const ProcessInfo&) override { FillLHS(rLHS,Evaluate()); }
    void CalculateRightHandSide(Vector& rRHS,const ProcessInfo&) override { FillRHS(rRHS,Evaluate()); }
    double ReferenceOverlapArea() const
    {
        KRATOS_ERROR_IF_NOT(mInitialized) << "Initialize condition first.";
        double a=0; for(const auto& s:mSamples) a+=s.weight; return a;
    }

private:
    bool mInitialized=false;
    double mSlaveOffset=0, mMasterOffset=0;
    ShellContact::Vec mNormal{};
    std::vector<Sample> mSamples;
    std::vector<ShellContact::History> mHistory;

    static std::array<const Variable<double>*,6> DofVariables()
    {
        return {&DISPLACEMENT_X,&DISPLACEMENT_Y,&DISPLACEMENT_Z,&ROTATION_X,&ROTATION_Y,&ROTATION_Z};
    }
    const Node& GetNodeAt(std::size_t i) const
    { return i<NS?GetParentGeometry()[i]:GetPairedGeometry()[i-NS]; }
    ShellContact::Parameters GetParameters() const
    {
        const auto& p=GetProperties();
        return {p[INITIAL_PENALTY],p.Has(SHELL_CONTACT_TANGENTIAL_PENALTY)?p[SHELL_CONTACT_TANGENTIAL_PENALTY]:0.,p[FRICTION_COEFFICIENT]};
    }
    static ShellContact::Vec ReferencePoint(const Node& rNode) {return {rNode.X0(),rNode.Y0(),rNode.Z0()};}
    static ShellContact::Vec ReferenceNormal(const GeometryType& g)
    {
        using namespace ShellContact;
        const auto a=cross(sub(ReferencePoint(g[1]),ReferencePoint(g[0])),sub(ReferencePoint(g[2]),ReferencePoint(g[0])));
        KRATOS_ERROR_IF(norm(a)<=0) << "Degenerate reference face.";
        return scale(1./norm(a),a);
    }
    static void CheckPlanar(const GeometryType& g,const ShellContact::Vec& n)
    {
        using namespace ShellContact;
        const auto x0=ReferencePoint(g[0]); double length=0;
        for(std::size_t i=1;i<g.PointsNumber();++i) length=std::max(length,norm(sub(ReferencePoint(g[i]),x0)));
        for(std::size_t i=1;i<g.PointsNumber();++i)
            KRATOS_ERROR_IF(std::abs(dot(sub(ReferencePoint(g[i]),x0),n))>1e-10*length) << "Nonplanar face.";
        if(g.PointsNumber()==4) {
            // V1 uses affine, convex quadrilaterals only. Bilinear warped/general quads are not qualified.
            const auto closure=sub(add(ReferencePoint(g[0]),ReferencePoint(g[2])),add(ReferencePoint(g[1]),ReferencePoint(g[3])));
            KRATOS_ERROR_IF(norm(closure)>1e-10*length) << "V1 requires parallelogram QUAD4 faces.";
        }
    }
    template<std::size_t N> static GeometryType::Pointer MakePhysicalFace(const GeometryType& g,const ShellContact::Vec& offset)
    {
        GeometryType::PointsArrayType points;
        for(std::size_t i=0;i<N;++i) {
            const auto x=ShellContact::add(ReferencePoint(g[i]),offset);
            points.push_back(Kratos::make_intrusive<Node>(g[i].Id(),x[0],x[1],x[2]));
        }
        if constexpr(N==3) return Kratos::make_shared<Triangle3D3<Node>>(points);
        else return Kratos::make_shared<Quadrilateral3D4<Node>>(points);
    }
    Assembly Evaluate() const
    {
        KRATOS_ERROR_IF_NOT(mInitialized) << "Initialize condition first.";
        ShellContact::DofVector<NS+NM> q{};
        const auto vars=DofVariables();
        for(std::size_t i=0;i<NS+NM;++i)
            for(std::size_t d=0;d<6;++d) q[6*i+d]=GetNodeAt(i).FastGetSolutionStepValue(*vars[d]);
        return ShellContact::Assemble<NS,NM>(mNormal,mSlaveOffset,mMasterOffset,GetParameters(),mSamples,q,mHistory);
    }
    static void FillLHS(Matrix& rLHS,const Assembly& a)
    {
        rLHS.resize(LocalSize,LocalSize,false);
        for(std::size_t i=0;i<LocalSize;++i) for(std::size_t j=0;j<LocalSize;++j) rLHS(i,j)=a.lhs[i][j];
    }
    static void FillRHS(Vector& rRHS,const Assembly& a)
    {
        rRHS.resize(LocalSize,false);
        for(std::size_t i=0;i<LocalSize;++i) rRHS[i]=a.rhs[i];
    }
    friend class Serializer;
    void save(Serializer&) const override { KRATOS_ERROR << "Fixed-pair contact restart is not supported in V1."; }
    void load(Serializer&) override { KRATOS_ERROR << "Fixed-pair contact restart is not supported in V1."; }
};
} // namespace Kratos
