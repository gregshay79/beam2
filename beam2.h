#pragma once

#include <iostream>
#include <vector>
#include <cmath>

#ifndef BEAM2_SUBMODULE
#include "../OpenGL/opengl3.h"
#else
#include "../OpenGL/opengl3.h"
int beam2_init(openGLframe &graphics);
#endif

#define MASTSEG 20

double calculateHollowTubeMomentOfInertia(double outerDiameter, double innerDiameter);
double calculateHollowTubeArea(double outerDiameter, double innerDiameter);

class BeamElement {
private:
    double length;           // Element length (m)
    double E;                // Young's modulus (Pa)
    double I;                // Second moment of area (m^4)
    double rho;              // Density (kg/m^3)
    double area;             // Cross-sectional area (m^2)

public:
    BeamElement(double _length, double _E, double _I, double _rho, double _area);
    Eigen::Matrix4d getStiffnessMatrix() const;
    Eigen::Matrix4d getMassMatrix() const;
};

class CantileverBeam {
private:
    double length;           // Total beam length (m)
    double E;                // Young's modulus (Pa)
    //double I;                // Second moment of area (m^4)
    double rho;              // Density (kg/m^3)
    double area;             // Cross-sectional area (m^2)
    int numElements;         // Number of finite elements
    double pointLoad;        // Point load at the free end (N)

    std::vector<BeamElement> elements;
    Eigen::MatrixXd globalStiffnessMatrix;
    Eigen::MatrixXd globalMassMatrix;
    Eigen::MatrixXd globalDampingMatrix;
    Eigen::VectorXd forceVector;

    // Pre-factorized mass matrix inverse for more efficient time integration
    Eigen::LLT<Eigen::MatrixXd> massMatrixSolver;

public:
    CantileverBeam(double _length, double _E, double _rho, double _area, int _numElements, double _pointLoad, double _outDia, double _inDia, double _taper);
    
    void simulateTimeDomain(openGLframe &_graphics, double duration, double timeStep, double dampingRatio = 0.05);


public:
    //void assembleGlobalMatrices();
    //void applyBoundaryConditions();
    //void applyLoads();
    //void solveStaticDisplacement();
    //void solveFrequencyAnalysis(int numModes);

};

class BeamElement3D {
private:
    double length;           // Element length (m)
    double E;                // Young's modulus (Pa)
    double G;                // Shear modulus (Pa)
    double Iyy;              // Second moment about y (m^4)
    double Izz;              // Second moment about z (m^4)
    double J;                // Polar moment / torsional constant (m^4)
    double rho;              // Density (kg/m^3)
    double area;             // Cross-sectional area (m^2)

public:
    BeamElement3D(double _length, double _E, double _G, double _Iyy, double _Izz, double _J, double _rho, double _area, double _outD);

    Eigen::Matrix<double, 12, 12> getStiffnessMatrix() const;
    Eigen::Matrix<double, 12, 12> getMassMatrix() const;
    double mass;             // mass of BeamElement
    double outD;            //outer diameter

};


class CantileverBeam3D {
private:
    //Model definitions:
    double length;           // Total beam length (m)
    double E;                // Young's modulus (Pa)
    double nu;               // Poisson's ratio
    double rho;              // Density (kg/m^3)
    double area;             // Cross-sectional area (m^2)
    double Iyy, Izz, J;      // section properties
    int numElements;         // Number of finite elements
    double baseOutd, IzzBase;
    double elementLength;
    double gamma, beta_nb;

    //Object state variables
    std::vector<BeamElement3D> elements;
    Eigen::MatrixXd globalStiffnessMatrix;
    Eigen::MatrixXd globalMassMatrix;
    Eigen::MatrixXd globalDampingMatrix;


    Eigen::VectorXd u;
    Eigen::VectorXd ref_pos; // reference position
    Eigen::VectorXd v; // velocity

    //Simulation variables
    int totalDOFs;// , activeDOFs;
    Eigen::MatrixXd Kactive, Mactive, Factive, Cactive;
    Eigen::GeneralizedSelfAdjointEigenSolver<Eigen::MatrixXd> solver;
    Eigen::VectorXd acc;
    Eigen::LLT<Eigen::MatrixXd> lltOfLHS;
    double timeStep;
    Eigen::Vector3d base_displacement;//Displacement of base from model to world coordinates.
    Eigen::Vector3d base_orientation; //XYZ Euler angles (derived, for display)
    Eigen::Matrix3d base_R = Eigen::Matrix3d::Identity(); //authoritative base rotation (no gimbal lock)
    Eigen::VectorXd base_velocity_world; // world coordinates

    // Coupling matrices: forces on active DOFs due to base motion
    //Eigen::MatrixXd K_coupling;  // K(active_rows, base_cols)
    //Eigen::MatrixXd C_coupling;  // C(active_rows, base_cols)
    //Eigen::MatrixXd M_coupling;   // M(active_rows, base_cols)

public:
    CantileverBeam3D(double _length, double _E, double _nu, double _rho, double _area,
        int _numElements, double _outDia, double _inDia, double _taper);

    //void solveStaticDisplacement(Eigen::VectorXd& forceVector);
    void setupTimeDomainSimulation(double _timeStep, double dampingRatio = 0.05);
    void stepForward(double timeStep, Eigen::VectorXd& forceVector);
    void visualize(openGLframe& graphics);
    void solveFrequencyAnalysis(int numModes);
    void draw(openGLframe& graphics);
    void AttachBase(double mass, Eigen::Vector3d rotationl_inertia);
    int DOF() { return totalDOFs; }
    double ElementLength() { return elementLength; }
    Eigen::VectorXd getBaseTransform(); // return both base displacement and orientation
    Eigen::VectorXd getBaseVelocity(); // return 
    Eigen::Matrix3d getBaseRotation() const { return base_R; } // hull-to-world rotation (without the beam frame offset)
    Eigen::VectorXd x_world; // segment position in world coordinates
    Eigen::Vector3d u_world[MASTSEG]; // segment alignment vectors in world coordinates (not normalized)
    //int masttieix[MASTSEG];
    //Eigen::Vector3d masttiepoint[34];
    double mass_function(int ix) { return elements[ix].mass; }
    double outer_diameter(int ix) { return elements[ix].outD; }
    Eigen::Vector3d alignment(int ix) { return u_world[ix]; }



    void simulateTimeDomain(openGLframe& graphics, double duration, double _timeStep, double _dampingRatio = 0.05);

    void simulateTimeDomain2(openGLframe& graphics, double duration, double timeStep, double dampingRatio = 0.05);
    
    // Get reaction forces at base (6 DOFs: Fx, Fy, Fz, Mx, My, Mz)
    //Eigen::VectorXd getBaseReactionForces() const;
    void jam_position(Eigen::Vector3d _new_position);
    void jam_orientation(Eigen::Vector3d _new_orientation);

    void showOnScreen(openGLframe& graphics, double dt = -1);
    // Eigen::Vector3d base0_global_equilibrium;
    // Eigen::Vector3d base1_global_equilibrium;
    void updateWorldModel();


private:
    //void applyBoundaryConditions();
    void assembleGlobalMatrices();
};

CantileverBeam3D make_beam();
