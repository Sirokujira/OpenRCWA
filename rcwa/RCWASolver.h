#pragma once
#include "defns.h"
#include <Eigen/Core>
#include <Eigen/Sparse>

#include <vector>
#include <map>
#include <memory>

class Layer;

class BlockToeplitzMatrixXcs;

class RCWASolver
{
public:
	int nx_; // number of different Fx harmonics
	int ny_; // number of different Fy harmonics

	scalar Lx_; // the spatial period along x direction
	scalar Ly_; // the spatial period along y direction

	// PML boundaries
	scalar b0_; // bottom of simulation region
	scalar b1_; // top of bottom PML region
	scalar u0_;
	scalar u1_;

	scalar l0_;
	scalar l1_;
	scalar r0_;
	scalar r1_;

	Eigen::VectorXcs Kx_;
	Eigen::VectorXcs Ky_;

	Eigen::MatrixXcs matKx_;
	Eigen::MatrixXcs matKy_;
	
	bool enablePML_;

	// Bloch wavevector offsets for oblique incidence [1/μm]
	scalar kx0_ = 0.0;
	scalar ky0_ = 0.0;

	std::vector< std::shared_ptr< Layer > > layers_;
	bool isLayerSolved_;

	std::vector<Eigen::MatrixXcs> interfacesE_;
	std::vector<Eigen::MatrixXcs> interfacesH_;
	std::vector<int> interfaceMap_;
	bool isInterfaceSolved_;

	std::vector<Eigen::MatrixXcs> taus_;


	Eigen::MatrixXcs Tdd_;
	Eigen::MatrixXcs Rud_;
	bool isScatterMatrixSolved_;

	friend class SegmentBase;
	friend class SegmentConverter;
	friend class SegmentSplitter;
	friend class AsymModeConverter;

public:
	RCWASolver(int nX, int nY)
	{
		nx_ = 2 * nX + 1;
		ny_ = 2 * nY + 1;
		Lx_ = -1.0;
		Ly_ = -1.0;

		enablePML_ = true;
		isLayerSolved_ = false;
		isInterfaceSolved_ = false;
		isScatterMatrixSolved_ = false;
	}
	
	~RCWASolver();

	RCWASolver(const RCWASolver& solver);
	
	void addLayer(const Layer& layer);

	int nLayerTypes() const { return layers_.size(); }
	
	std::shared_ptr<const Layer> getLayer(int index) { return layers_[index]; }
	
	void solve(
		scalar lambda,
		const std::vector<int>& layerStack,
		const std::vector<scalar>& thickness,
		const std::vector<scalar>* translation = nullptr);

	void saveModeImage(const std::string& filename,
		int layerType, int modeIndex,
		FieldComponent opt, int nResX, int nResY);

	void saveFieldImage(
		const std::string& filename,
		SliceType sliceType,
		scalar sliceCoord,
		FieldComponent fieldComponent,
		SaveOption opt,
		int inputMode,
		const std::vector<int>& layerStack,
		const std::vector<scalar>& thickness,
		const std::vector<scalar>* translation = nullptr);

	void saveFieldImage(
		const std::string& filename,
		SliceType sliceType,
		scalar sliceCoord,
		FieldComponent fieldComponent,
		SaveOption opt,
		const std::vector<std::pair<int, scalex>>& inputCoeffs,
		const std::vector<int>& layerStack,
		const std::vector<scalar>& thickness,
		const std::vector<scalar>* translation = nullptr);
	
	void saveDeviceImage(
		const std::string& filename,
		SliceType sliceType,
		scalar sliceCoord,
		const std::vector<int>& layerStack,
		const std::vector<scalar>& thickness,
		const std::vector<scalar>* translation = nullptr);
				
	void findGuidedModes(
		std::vector<std::pair<int, scalex>>& guidedModeRecords,
		int layerType,
		scalar k0,
		scalar imagCoeff,
		scalar realCoeffMin,
		scalar realCoeffMax);

	scalex rud(int row, int col) const;
	scalex tdd(int row, int col) const;

    const Eigen::MatrixXcs& Tdd() const { return Tdd_; }
    const Eigen::MatrixXcs& Rud() const { return Rud_; }
    
	scalar transmittance(
		int inputMode,
		int outputMode) const;

	scalar reflectance(
		int inputMode,
		int outputMode) const;

	scalar transmittance(int inputMode) const;
	
	scalar reflectance(int inputMode) const;

	// px/py は複素振幅 (円偏波・任意位相の偏波に対応)。scalar からは暗黙変換される。
	void generateHorizontalPlaneWave(
		scalex px,
		scalex py,
		int layerType,
		Eigen::VectorXcs& c);

	void scatterPlaneWave(
		const Eigen::VectorXcs& cInc,
		int refLayerType,
		int trnLayerType,
		scalar k0,
		Eigen::VectorXs& REF,
		Eigen::VectorXs& TRN,
		Eigen::VectorXcs* rAmp = nullptr,   // 次数別の複素振幅 [Ex; Ey; Ez]
		Eigen::VectorXcs* tAmp = nullptr);  // (3·nDim。省略可、単位振幅の入射に対する比)

	// 上の後半。反射・透過の横電場の次数別振幅 rxy, txy ([Ex; Ey]) から効率を求める
	void planeWaveEfficiency(
		const Eigen::VectorXcs& rxy,
		const Eigen::VectorXcs& txy,
		int refLayerType,
		int trnLayerType,
		scalar k0,
		Eigen::VectorXs& REF,
		Eigen::VectorXs& TRN,
		Eigen::VectorXcs* rAmp = nullptr,
		Eigen::VectorXcs* tAmp = nullptr);

	// 鏡像対称な構造を、偶奇の組ごとの小さな行列で解く (MirrorSymmetry.cpp)。
	// 全層が共通の鏡像面を持ち、入射面がその面に含まれる軸 (ky0 = 0 なら y、
	// kx0 = 0 なら x) を使う。1 軸で行列は 1/2 が 2 組、2 軸なら 1/4 が 2 組で済む。
	// incident の列 = 入射の横電場 (px, py)。rxy, txy は列ごとの [Ex; Ey]。
	// 使える対称性が無ければ何もせず false (solve() で解くこと)
	bool solveByMirrorSymmetry(
		scalar lambda,
		const std::vector<int>& layerStack,
		const std::vector<scalar>& thickness,
		const Eigen::Matrix<scalex, 2, Eigen::Dynamic>& incident,
		Eigen::MatrixXcs& rxy,
		Eigen::MatrixXcs& txy);

	bool isLayerSolved() const { return isLayerSolved_; }
	bool isInterfaceSolved() const { return isInterfaceSolved_; }
	bool isScatterMatrixSolved() const { return isScatterMatrixSolved_; }

	void enablePML() { enablePML_ = true; }
	void disablePML() { enablePML_ = false; }

	// Set the Bloch wavevector offset for oblique incidence (in 1/μm).
	// Call before solve(). kx0 = k0*n_inc*sin(θ)*cos(φ), ky0 = …*sin(φ).
	void setBlochWavevector(scalar kx0, scalar ky0) { kx0_ = kx0; ky0_ = ky0; }
	
    void evaluateKMatrices(Eigen::MatrixXcs& Kx, Eigen::MatrixXcs& Ky);

    int nx() const { return nx_; }
    int ny() const { return ny_; }
private:
	void solveLayers(scalar lambda);

	void solveInterfaces(const std::vector<int>& layerStack,
		const std::vector<scalar>* translation = nullptr);

	void solveScatterMatrix(const std::vector<int>& layerStack,
		const std::vector<scalar>& thickness);
	
	void evaluateKMatrices(
		int nx, int ny);
	
	void evaluateAlphaBeta(
		Eigen::DiagonalMatrixXcs& alpha,
		Eigen::DiagonalMatrixXcs& beta);

	void evaluatePML(
		scalex gamma,
		BlockToeplitzMatrixXcs& Fx,
		BlockToeplitzMatrixXcs& Fy);

	void evaluateScatterMatrix(
		Eigen::MatrixXcs& Tdd,
		Eigen::MatrixXcs& Rud,
		const std::vector<int>& layerStack,
		const std::vector<scalar>& thickness);
	
	void evaluateInterfaces(
		std::vector<Eigen::MatrixXcs>& interfacesE,
		std::vector<Eigen::MatrixXcs>& interfacesH,
		std::vector<int>& interfaceMap,
		const std::vector<int>& layerStack,
		const std::vector<scalar>* translation = nullptr);

	void evaluateIntermediateField(
		std::vector<Eigen::VectorXcs>& c_m,
		std::vector<Eigen::VectorXcs>& c_p,
		int inputMode,
		const std::vector<int>& layerStack,
		const std::vector<scalar>& thickness);
	
	void evaluateIntermediateField(
		std::vector<Eigen::VectorXcs>& c_m,
		std::vector<Eigen::VectorXcs>& c_p,
		const std::vector<std::pair<int, scalex>>& inputCoeffs,
		const std::vector<int>& layerStack,
		const std::vector<scalar>& thickness);
};