#pragma once
#include "DataStructures.hpp"
#include "LightwaveExplorerHelpers.h"
#include "LightwaveExplorerUtilities.h"
#include <atomic>
#include <concepts>
#include <string>

class LoadedInputData {
    public:
    std::string contents_;
    std::string path_;
    bool hasData = false;
    LoadedInputData(){}
    LoadedInputData(const std::string& path){
        path_ = path;
        std::ifstream file(path_, std::ios::binary);
        if(file.fail()) return;
        contents_ = std::string((std::istreambuf_iterator<char>(file)), std::istreambuf_iterator<char>());
        hasData = contents_.size() > 1;
    }


    //method to output the saved data to a complex spectrum (e.g. reflectivity or transmission)
    //assuming the data format is: wavelength (nm) | R (0.0 to 1.0) | phase(rad)
    template<typename deviceFP>
    std::vector<std::complex<deviceFP>> to_complex_spectrum(const int64_t Nfreq, const double fStep) {
        std::vector<std::complex<deviceFP>> complexReflectivity(Nfreq, std::complex<deviceFP>(0.0,0.0));
        if (!hasData) {
            return complexReflectivity;
        }

        std::stringstream fs(contents_);
        int64_t maxFileSize = 16384;
        int64_t currentRow = 0;
        constexpr double c = 1e9 * lightC<double>();
        struct Reflectivity{
            double f;
            std::complex<double> R;
        };

        std::vector<Reflectivity> loadedReflectivities;
        loadedReflectivities.reserve(8192);
        loadedReflectivities.push_back({0.0,{0.0,0.0}});
        double minFrequency{};
        double maxFrequency{};
        while (fs.good() && currentRow < maxFileSize) {
            double wavelength;
            double R;
            double phase;
            fs >> wavelength >> R >> phase;
            double f = c/wavelength;
            //store in complex as {R, phase}
            loadedReflectivities.push_back({
                f,
                std::complex<double>(R,phase)});
            if (currentRow == 0) {
                minFrequency = f;
                maxFrequency = f;
            }
            else {
                maxFrequency = maxN(maxFrequency, f);
                minFrequency = minN(minFrequency, f);
            }
            currentRow++;
        }

        std::sort(
            loadedReflectivities.begin(),
            loadedReflectivities.end(),
            [](const auto& lhs, const auto& rhs) {
                return lhs.f < rhs.f;
            }
        );

        double currentFrequency = 0;
        double df;
        for (int64_t i = 1; i < Nfreq; i++) {
            currentFrequency = i * fStep;
            if ((currentFrequency > minFrequency) && (currentFrequency < maxFrequency)) {
                //find the first frequency greater than the current value
                int64_t j = 0;
                while (loadedReflectivities[j].f < currentFrequency) {
                    j++;
                }
                //linear interpolation
                df = loadedReflectivities[j].f - loadedReflectivities[j-1].f;
                double t = (currentFrequency - loadedReflectivities[j-1].f)/df;
                std::complex<double> currentValue =
                    (1.0 - t)* loadedReflectivities[j-1].R
                    + t * loadedReflectivities[j].R;

                //put in complex representation
                currentValue =
                    std::sqrt(std::abs(currentValue.real())) *
                    std::exp(std::complex<double>(0.0,currentValue.imag()));
                complexReflectivity[i] = std::complex<deviceFP>(
                    static_cast<deviceFP>(currentValue.real()),
                    static_cast<deviceFP>(currentValue.imag()));
            }
            else{
                complexReflectivity[i] = {};
            }
        }
        return complexReflectivity;
    }

    LoadedInputData(const std::string& zipPath, const std::string& filename){
        if(zipContainsFile(zipPath, filename)){
            std::vector<char> data;
            zipIntoMemory(zipPath,filename,data);
            if(data.size()<1) return;
            contents_ = std::string(data.begin(),data.end());
            path_ = filename;
            hasData = true;
        }
    }
};

template <std::floating_point T>
struct GridDescription{
    uint32_t is_cylindric = 0;
    uint32_t is_3d = 0;
    uint32_t has_plasma = 0;
    uint32_t is_nonlinear = 0;
    uint32_t uses_millers_rule = 0;
    uint32_t force_linear = 0;
    uint32_t n_time = 0;
    uint32_t n_freq = 0;
    uint32_t n_space_x = 0;
    uint32_t n_space_y = 0;
    uint32_t n_grid_real = 0;
    uint32_t n_grid_complex = 0;
    T fft_normalization = 0;
    int crystal_axes = 0;
    int sellmeier_type = 0;
    T crystal_theta;
    T crystal_phi;
    T frequency_center = 0;
    T frequency_step = 0;
    T dt = 0;
    T dx = 0;
    T dk_x = 0;
    T dk_y = 0;
    T dz = 0;
    int64_t n_steps = 0;
    int n_thread = 0;
    int n_blocks_complex = 0;
    int n_blocks = 0;
    T chi2_tensor[18] = { 0 };
    T chi3_tensor[81] = { 0 };
    T reference_frequencies[7] = { 0 };
    T rotation_forward[9] = { 0 };
    T rotation_backward[9] = { 0 };
    T sellmeier_coefficients[66] = { 0 };
    NonlinearPropertyFlags nonlinear_switches{};
    std::complex<T> n0 = 0.0;
    //fixed length arrays
    PlasmaParameters<T> plasma_params = {}; //[dt^2 * e^2/m * nonlinearAbsorptionStrength, gamma]
};
//Simulation parameter class containing the complete description of the running simulation
//intended only to be present on the CPU, as certain contents (std::array, std::string) can not
//be assumed to be implemented on the device.
class SimulationParameterSet {
public:
    double rStep = 0;
    double tStep = 0;
    double fStep = 0;
    double kStep = 0;
    double propagationStep = 0;
    int64_t Npropagation = 0;
    int64_t Ntime = 0;
    int64_t Nfreq = 0;
    int64_t Nspace = 0;
    int64_t Nspace2 = 0;
    int64_t Ngrid = 0;
    int64_t NgridC = 0;
    int64_t Nsims = 0;
    int64_t Nsims2 = 0;
    std::atomic_uint32_t* progressCounter = 0;
    int64_t NsimsCPU = 0;
    Pulse<double> pulse1;
    Pulse<double> pulse2;
    double spatialWidth = 0;
    double spatialHeight = 0;
    double timeSpan = 0;
    int materialIndex = 0;
    int materialIndexAlternate = 0;
    double bandGapElectronVolts = 0;
    double effectiveMass = 0;
    double nonlinearAbsorptionStrength = 0;
    double startingCarrierDensity = 0;
    double drudeGamma = 0;
    double crystalTheta = 0;
    double crystalPhi = 0;
    double crystalThickness = 0;
    double* chi2Tensor = 0;
    double* chi3Tensor = 0;
    double* sellmeierCoefficients = 0;
    int sellmeierType = 0;
    int axesNumber = 0;
    NonlinearPropertyFlags nonlinearSwitches = {};
    bool isCylindric = 0;
    bool is3D = 0;
    bool isFDTD = 0;
    int symmetryType = 0;
    bool useOpenMP = true;
    //loaded FROG/EOS fields
    std::complex<double>* loadedField1 = 0;
    std::complex<double>* loadedField2 = 0;
    double* loadedFullGrid1 = 0;
    double* loadedFullGrid2 = 0;
    bool field1IsAllocated = 0;
    bool field2IsAllocated = 0;
    int pulse1FileType = 0;
    int pulse2FileType = 0;
    LoadedInputData pulse1LoadedData;
    LoadedInputData pulse2LoadedData;
    LoadedInputData fittingLoadedData;
    int pulsetype = 0;
    double* ExtOut = 0;
    std::complex<double>* EkwOut = 0;
    double* totalSpectrum = 0;
    int memoryError = 0;
    int assignedGPU = 0;
    int plotSim = 0;
    CrystalEntry* crystalDatabase = 0;
    int batchIndex = 0;
    int batchIndex2 = 0;
    double batchDestination = 0;
    double batchDestination2 = 0;
    std::string outputBasePath;
    RunTypes runType = RunTypes::normal;
    bool runningOnCPU = 0;

    //sequence
    bool isInSequence = 0;
    bool isFollowerInSequence = 0;
    bool isReinjecting = 0;
    bool forceLinear = 0;
    std::string sequenceString;
    double i37 = 0.0;
    int64_t batchLoc1 = 0;
    int64_t batchLoc2 = 0;
    std::vector<LoadedInputData> optics{};

    //fitting
    bool isInFittingMode = false;
    std::string fittingString;
    std::array<double, 256> fittingArray = {};
    double* fittingReference = 0;
    int Nfitting = 0;
    int fittingMode = 0;
    int fittingMaxIterations = 0;
    int64_t fittingROIstart = 0;
    int64_t fittingROIstop = 0;
    int64_t fittingROIsize = 0;
    std::array<double, 64> fittingResult = {};
    std::array<double, 64> fittingError = {};

    //Status
    bool isRunning = false;
    bool isGridAllocated = false;
    bool cancellationCalled = false;
    bool CUDAavailable = false;
    bool SYCLavailable = false;
    int cudaGPUCount = 0;
    int syclGPUCount = 0;

	static constexpr std::array<double, 38> multipliers = { 0,
        1, 1, 1e12, 1e12,
        1e12, 1e12, vPi<double>(), vPi<double>(),
        1e-15, 1e-15, 1e-30, 1e-30,
        1e-45, 1e-45, 1e-6, 1e-6,
        1e-6, 1e-6,
        1e-6, 1e-6, 1e-6, 1e-6,
        deg2Rad<double>(), deg2Rad<double>(), deg2Rad<double>(), deg2Rad<double>(),
        1, 1, deg2Rad<double>(), deg2Rad<double>(),
        1, 1e12, 1, 1e-6,
        1e-9, 1, 1 };

    [[nodiscard]] constexpr double getByNumberWithMultiplier(const std::size_t index) {
        if (index == 0 || index == 36 || index >= multipliers.size()) return 0.0;
        return  getByNumber(index) / multipliers[index];
    }

    [[nodiscard]] constexpr bool hasPlasma() const {
        return nonlinearAbsorptionStrength > 0.0 || startingCarrierDensity > 0.0;
    }

    std::complex<double> sellmeier(
		double ls,
		const double omega,
		const double* a,
		const int eqn) const {
		const double omega2 = omega * omega;
		double realPart;
		std::complex<double> compPart;
		switch (eqn) {
		case 0:
			if (ls == -a[3] || ls == -a[6] || ls == -a[9] || ls == -a[12]) return std::complex<double>{};
			realPart = a[0]
				+ (a[1] + a[2] * ls) / (ls + a[3])
				+ (a[4] + a[5] * ls) / (ls + a[6])
				+ (a[7] + a[8] * ls) / (ls + a[9])
				+ (a[10] + a[11] * ls) / (ls + a[12])
				+ a[13] * ls
				+ a[14] * ls * ls
				+ a[15] * ls * ls * ls;
			compPart = kLorentzian<double>() * a[16]
				/ std::complex<double>(a[17] - omega2, a[18] * omega)
				+ kLorentzian<double>() * a[19]
				/ std::complex<double>(a[20] - omega2, a[21] * omega);
			return std::sqrt(std::max(realPart, 0.9) + compPart);
		case 1:
			//up to 7 Lorentzian lines
			compPart = a[1] / std::complex<double>(a[2] - omega2, a[3] * omega)
				+ a[4] / std::complex<double>(a[5] - omega2, a[6] * omega)
				+ a[7] / std::complex<double>(a[8] - omega2, a[9] * omega)
				+ a[10] / std::complex<double>(a[11] - omega2, a[12] * omega)
				+ a[13] / std::complex<double>(a[14] - omega2, a[15] * omega)
				+ a[16] / std::complex<double>(a[17] - omega2, a[18] * omega)
				+ a[19] / std::complex<double>(a[20] - omega2, a[21] * omega);
			compPart *= kLorentzian<double>();
			compPart += a[0];
			return std::complex<double>((
				std::sqrt(compPart)).real(),
				-std::abs((std::sqrt(compPart)).imag()));

		case 100:
		{
			if (ls == -a[3]
				|| ls == -a[6]
				|| ls == -a[9]
				|| ls == -a[12]) return std::complex<double>{};
		}
		realPart = a[0]
			+ (a[1] + a[2] * ls) / (ls + a[3])
			+ (a[4] + a[5] * ls) / (ls + a[6])
			+ (a[7] + a[8] * ls) / (ls + a[9])
			+ (a[10] + a[11] * ls) / (ls + a[12])
			+ a[13] * ls
			+ a[14] * ls * ls
			+ a[15] * ls * ls * ls;

		return std::complex<double>(std::sqrt(maxN(realPart, 0.9f)), 0.0f);
		}
		return std::complex<double>(1.0,0.0);
	}

    constexpr double getByNumber(const std::size_t index) {
        switch (index) {
        case 0:
            return 0.0;
        case 1:
            return pulse1.energy;
        case 2:
            return pulse2.energy;
        case 3:
            return pulse1.frequency;
        case 4:
            return pulse2.frequency;
        case 5:
            return pulse1.bandwidth;
        case 6:
            return pulse2.bandwidth;
        case 7:
            return pulse1.cep;
        case 8:
            return pulse2.cep;
        case 9:
            return pulse1.delay;
        case 10:
            return pulse2.delay;
        case 11:
            return pulse1.gdd;
        case 12:
            return pulse2.gdd;
        case 13:
            return pulse1.tod;
        case 14:
            return pulse2.tod;
        case 15:
            return pulse1.phaseMaterialThickness;
        case 16:
            return pulse2.phaseMaterialThickness;
        case 17:
            return pulse1.beamwaist;
        case 18:
            return pulse2.beamwaist;
        case 19:
            return pulse1.x_offset;
        case 20:
            return pulse2.x_offset;
        case 21:
            return pulse1.z_offset;
        case 22:
            return pulse2.z_offset;
        case 23:
            return pulse1.angle_x_offset;
        case 24:
            return pulse2.angle_x_offset;
        case 25:
            return pulse1.polarizationAngle;
        case 26:
            return pulse2.polarizationAngle;
        case 27:
            return pulse1.circularity;
        case 28:
            return pulse2.circularity;
        case 29:
            return crystalTheta;
        case 30:
            return crystalPhi;
        case 31:
            return nonlinearAbsorptionStrength;
        case 32:
            return drudeGamma;
        case 33:
            return effectiveMass;
        case 34:
            return crystalThickness;
        case 35:
            return propagationStep;
        case 36:
            return 0.0;
        case 37:
            return i37;
        default:
            return 0.0;
        };
    }
    void setByNumber(const int64_t index, const double value);
    void setByNumberWithMultiplier(const std::size_t index, const double value);
    int loadSavedFields(const std::string& outputBase, bool isZipFile);
    int loadReferenceSpectrum();
    int readInputParametersFile(CrystalEntry* crystalDatabasePtr, const std::string filePath);
    std::string settingsString();
    int saveSettingsFile();
    double saveSlurmScript(const std::string& gpuType, int gpuCount, bool useJobArray, int64_t totalSteps, std::vector<SimulationParameterSet>& params, const class CrystalDatabase& db);
    int readFittingString();


    template <std::floating_point F>
    GridDescription<F> grid_description() const {
        GridDescription<F> result{};
        result.n_time = Ntime;
        result.n_space_x = Nspace;
        result.n_space_y = Nspace2;
        result.is_3d = is3D;
        result.n_freq = (Ntime / 2 + 1);
        result.n_grid_real = Ntime * Nspace * Nspace2;
        result.n_grid_complex = result.n_freq * Nspace * Nspace2; //size of the positive frequency side of the grid
        result.fft_normalization = static_cast<F>(1.0 / result.n_grid_real);
        result.dt = static_cast<F>(tStep);
        result.dx = static_cast<F>(rStep);
        result.dk_x = static_cast<F>(twoPi<double>() / (Nspace * rStep));
        result.dk_y = static_cast<F>(twoPi<double>() / (Nspace2 * rStep));
        result.frequency_step = static_cast<F>(fStep);
        result.n_steps = static_cast<int64_t>(round(crystalThickness / propagationStep));
        result.dz = static_cast<F>(crystalThickness / (result.n_steps)); //adjust step size so that thickness can be varied continuously by fitting
        result.crystal_axes = axesNumber;
        result.sellmeier_type = sellmeierType;
        result.crystal_phi = static_cast<F>(crystalPhi);
        result.crystal_theta = static_cast<F>(crystalTheta);
        result.frequency_center = static_cast<F>(pulse1.frequency);
        result.n_thread = threadsPerBlock;
        result.n_blocks = static_cast<int>(result.n_grid_real / threadsPerBlock);
        result.n_blocks_complex = static_cast<int>(result.n_grid_complex / threadsPerBlock);
        result.is_cylindric = isCylindric;
        result.force_linear = forceLinear;
        result.is_nonlinear = (nonlinearSwitches.hasChi2 || nonlinearSwitches.hasChi3);
        result.uses_millers_rule = (crystalDatabase[materialIndex].nonlinearReferenceFrequencies[0]) != 0.0;
        result.n0 = sellmeier(
            twoPi<double>()/result.frequency_center,
            twoPi<double>()*result.frequency_center,
            sellmeierCoefficients, //check if I need an offset based on pulse polarization
            sellmeierType);
        if (nonlinearAbsorptionStrength > 0. || startingCarrierDensity > 0) {
            result.has_plasma = true;
            result.is_nonlinear = true;
        }

        if (result.force_linear) {
            result.has_plasma = false;
            result.is_nonlinear = false;
        }

        double cosT = cos(crystalTheta);
        double sinT = sin(crystalTheta);
        double cosP = cos(crystalPhi);
        double sinP = sin(crystalPhi);
        double forward[9] =
        { cosT * cosP, sinP, -sinT * cosP, -sinP * cosT, cosP, sinP * sinT, sinT, 0, cosT };
        double backward[9] =
        { cosT * cosP, -sinP * cosT, sinT, sinP, cosP, 0, -sinT * cosP, sinP * sinT, cosT };
        for (int64_t i = 0; i < 9; i++) {
            result.rotation_forward[i] = static_cast<F>(forward[i]);
            result.rotation_backward[i] = static_cast<F>(backward[i]);
        }

        result.plasma_params.fieldExponent = static_cast<int>(ceil(bandGapElectronVolts * 241.79893e12 / pulse1.frequency) - 2);
        result.plasma_params.nonlinearAbsorption = nonlinearAbsorptionStrength; //nonlinear absorption strength parameter
        result.plasma_params.drudeGamma = drudeGamma; //gamma
        result.plasma_params.initialDensity = startingCarrierDensity;
        result.plasma_params.energyFactor = tStep / (elCharge<double>() * bandGapElectronVolts);
        if (nonlinearAbsorptionStrength > 0.) {
            result.plasma_params.integrationFactor = tStep
                * 2.817832e-08 / (effectiveMass * eps0<double>()); // dt*e* e / epsilon0*m;
        }
        else {
            result.plasma_params.integrationFactor = 0.0;
        }

        for (int j = 0; j < 18; ++j) {
            result.chi2_tensor[j] = static_cast<F>(2e-12 * chi2Tensor[j]); //go from d in pm/V to chi2 in m/V
            if (j > 8) result.chi2_tensor[j] *= 2.0; //multiply cross-terms by 2 for consistency with convention
        }

        for (int j = 0; j < 7; j++){
            result.reference_frequencies[j] = crystalDatabase[materialIndex].nonlinearReferenceFrequencies[j];
        }

        for (int j = 0; j < 66; j++){
            result.sellmeier_coefficients[j] = crystalDatabase[materialIndex].sellmeierCoefficients[j];
        }

        result.nonlinear_switches = nonlinearSwitches;

        for (int64_t i = 0; i < 81; i++) {
            result.chi3_tensor[i] = static_cast<F>(chi3Tensor[i]);
        }
        return result;
    }

    template <typename deviceFP, typename C>
    void initializeDeviceParameters(DeviceParameterSet<deviceFP, C>* s) {
        (*s).Ntime = Ntime;
        (*s).Nspace = Nspace;
        (*s).Nspace2 = Nspace2;
        (*s).is3D = is3D;
        (*s).Nfreq = ((*s).Ntime / 2 + 1);
        (*s).Ngrid = (*s).Ntime * (*s).Nspace * (*s).Nspace2;
        (*s).NgridC = (*s).Nfreq * (*s).Nspace * (*s).Nspace2; //size of the positive frequency side of the grid
        (*s).fftNorm = static_cast<deviceFP>(1.0 / (*s).Ngrid);
        (*s).dt = static_cast<deviceFP>(tStep);
        (*s).dx = static_cast<deviceFP>(rStep);
        (*s).dk1 = static_cast<deviceFP>(twoPi<double>() / (Nspace * rStep));
        (*s).dk2 = static_cast<deviceFP>(twoPi<double>() / (Nspace2 * rStep));
        (*s).fStep = static_cast<deviceFP>(fStep);
        (*s).Nsteps = static_cast<int64_t>(round(crystalThickness / propagationStep));
        (*s).h = static_cast<deviceFP>(crystalThickness / ((*s).Nsteps)); //adjust step size so that thickness can be varied continuously by fitting
        (*s).axesNumber = axesNumber;
        (*s).sellmeierType = sellmeierType;
        (*s).crystalPhi = static_cast<deviceFP>(crystalPhi);
        (*s).crystalTheta = static_cast<deviceFP>(crystalTheta);
        (*s).f0 = static_cast<deviceFP>(pulse1.frequency);
        (*s).Nthread = threadsPerBlock;
        (*s).Nblock = static_cast<int>((*s).Ngrid / threadsPerBlock);
        (*s).NblockC = static_cast<int>((*s).NgridC / threadsPerBlock);
        (*s).isCylindric = isCylindric;
        (*s).forceLinear = forceLinear;
        (*s).isNonLinear = (nonlinearSwitches.hasChi2 || nonlinearSwitches.hasChi3);
        (*s).isUsingMillersRule = (crystalDatabase[materialIndex].nonlinearReferenceFrequencies[0]) != 0.0;

        if (nonlinearAbsorptionStrength > 0. || startingCarrierDensity > 0) {
            (*s).hasPlasma = true;
            (*s).isNonLinear = true;
        }
        else {
            (*s).hasPlasma = false;
        }

        if ((*s).forceLinear) {
            (*s).hasPlasma = false;
            (*s).isNonLinear = false;
        }
    }

    template <typename deviceFP, typename C>
    void fillRotationMatricies(DeviceParameterSet<deviceFP, C>* s) {
        double cosT = cos(crystalTheta);
        double sinT = sin(crystalTheta);
        double cosP = cos(crystalPhi);
        double sinP = sin(crystalPhi);
        double forward[9] =
        { cosT * cosP, sinP, -sinT * cosP, -sinP * cosT, cosP, sinP * sinT, sinT, 0, cosT };

        //reverse direction (different order of operations)
        double backward[9] =
        { cosT * cosP, -sinP * cosT, sinT, sinP, cosP, 0, -sinT * cosP, sinP * sinT, cosT };

        for (int64_t i = 0; i < 9; i++) {
            (*s).rotationForward[i] = (deviceFP)forward[i];
            (*s).rotationBackward[i] = (deviceFP)backward[i];
        }
    }

    template<typename deviceFP, typename C>
    void finishConfiguration(DeviceParameterSet<deviceFP,C>* s) {
        int64_t beamExpansionFactor = 1;
        if ((*s).isCylindric) {
            beamExpansionFactor = 2;
        }
        //second polarization grids are to pointers within the first polarization
        //to have contiguous memory
        (*s).gridETime2 = (*s).gridETime1 + (*s).Ngrid;
        (*s).workspace2 = (*s).workspace1 + (*s).NgridC;
        (*s).gridPolarizationTime2 = (*s).gridPolarizationTime1 + (*s).Ngrid;
        (*s).workspace2P = (*s).workspace1 + beamExpansionFactor * (*s).NgridC;
        (*s).k2 = (*s).k1 + (*s).NgridC;
        (*s).chiLinear2 = (*s).chiLinear1 + (*s).Nfreq;
        (*s).fieldFactor2 = (*s).fieldFactor1 + (*s).Nfreq;
        (*s).inverseChiLinear2 = (*s).inverseChiLinear1 + (*s).Nfreq;
        (*s).gridRadialLaplacian2 = (*s).gridRadialLaplacian1 + (*s).Ngrid;
        (*s).gridPropagationFactor1Rho2 = (*s).gridPropagationFactor1Rho1 + (*s).NgridC;
        (*s).gridPolarizationFactor2 = (*s).gridPolarizationFactor1 + (*s).NgridC;
        (*s).gridEFrequency1Next2 = (*s).gridEFrequency1Next1 + (*s).NgridC;
        (*s).gridPropagationFactor2 = (*s).gridPropagationFactor1 + (*s).NgridC;
        (*s).gridEFrequency2 = (*s).gridEFrequency1 + (*s).NgridC;

        PlasmaParameters<double> plasmaParameters = {};
        plasmaParameters.fieldExponent = static_cast<int>(ceil(bandGapElectronVolts * 241.79893e12 / pulse1.frequency) - 2);
        plasmaParameters.nonlinearAbsorption = nonlinearAbsorptionStrength; //nonlinear absorption strength parameter
        plasmaParameters.drudeGamma = drudeGamma; //gamma
        plasmaParameters.initialDensity = startingCarrierDensity;
        plasmaParameters.energyFactor = tStep / (elCharge<double>() * bandGapElectronVolts);
        if (nonlinearAbsorptionStrength > 0.) {
            plasmaParameters.integrationFactor = tStep
                * 2.817832e-08 / (effectiveMass * eps0<double>()); // dt*e* e / epsilon0*m;
        }
        else {
            plasmaParameters.integrationFactor = 0.0;
        }

        for (int j = 0; j < 18; ++j) {
            (*s).chi2Tensor[j] = static_cast<deviceFP>(2e-12 * chi2Tensor[j]); //go from d in pm/V to chi2 in m/V
            if (j > 8) (*s).chi2Tensor[j] *= 2.0; //multiply cross-terms by 2 for consistency with convention
        }

        (*s).nonlinearSwitches = nonlinearSwitches;

        for (int64_t i = 0; i < 81; i++) {
            (*s).chi3Tensor[i] = static_cast<deviceFP>(chi3Tensor[i]);
        }


        (*s).plasmaParameters = plasmaParameters;
    }
};

class SimulationBatch {
    std::vector<double> Ext;
    std::vector<std::complex<double>> Ekw;
    std::vector<std::complex<double>> loadedField1;
    std::vector<std::complex<double>> loadedField2;
    std::vector<double> loadedFullGrid1;
    std::vector<double> loadedFullGrid2;
    std::vector<double> fitReference;
    std::vector<double> totalSpectrum;
    int64_t Nsimstotal = 0;
    int64_t Nsims = 0;
    int64_t Nsims2 = 0;
    int64_t Nfreq = 0;
    int64_t Ngrid = 0;
    int64_t NgridC = 0;
public:
    std::vector<LoadedInputData> optics;
    std::vector<SimulationParameterSet> parameters;
    std::vector<std::shared_mutex> mutexes = std::vector<std::shared_mutex>(1);

    SimulationBatch() {
        parameters = std::vector<SimulationParameterSet>(1);
    }
    ~SimulationBatch() {
        std::for_each(mutexes.begin(), mutexes.end(),
            [](std::shared_mutex& m) {std::lock_guard<std::shared_mutex> lock(m); });
    }
    void configure(bool allocateFields=true);
    void configureCounter();
    void loadPulseFiles();
    void loadOptics(const std::string& zipPath);
    int saveDataSet();
    [[nodiscard]] double* getExt(int64_t i) {
        return &Ext.data()[i * Ngrid * 2];
    }
    [[nodiscard]] std::complex<double>* getEkw(int64_t i) {
        return &Ekw.data()[i * NgridC * 2];
    }
    [[nodiscard]] double* getTotalSpectrum(int64_t i) {
        return &totalSpectrum.data()[i * 3 * Nfreq];
    }
    [[nodiscard]] std::vector<SimulationParameterSet>& getParameterVector() {
        return parameters;
    }
    [[nodiscard]] SimulationParameterSet* sCPU() {
        return parameters.data();
    }

    [[nodiscard]] SimulationParameterSet& base() {
        return parameters[0];
    }
};

template <typename deviceComplex>
struct VisualizationAllocation{
    LWEDevice* parentDevice;
    int64_t width = 0;
    int64_t height = 0;
    int64_t Nimage = 0;
    int64_t Ngrid = 0;
    int64_t Ngrid_complex = 0;
    int64_t Nt = 0;
    int64_t Nx = 0;
    int64_t Ny = 0;

    bool frequencyGridMomentum = true;
    LWEBuffer<float> gridTimeSpace;
    LWEBuffer<deviceComplex> gridFrequency;
    LWEBuffer<uint8_t> imageGPU;
    LWEBuffer<float> red;
    LWEBuffer<float> green;
    LWEBuffer<float> blue;
    std::vector<uint8_t> image;
    DeviceParameterSet<float, deviceComplex> parameterSet;
    LWEBuffer<DeviceParameterSet<float, deviceComplex>> parameterSet_deviceCopy;
    std::mutex memoryMutex;
    VisualizationAllocation(){}

    VisualizationAllocation(LWEDevice* d, int64_t init_width, int64_t init_height, SimulationParameterSet* sCPU) :
        parentDevice(d),
        width(init_width),
        height(init_height),
        Nimage(width * height * 4),
        Ngrid(sCPU->Ngrid),
        Ngrid_complex(sCPU->NgridC),
        Nt(sCPU->Ntime),
        Nx(sCPU->Nspace),
        Ny(sCPU->Nspace2),
        gridTimeSpace(d, 2*Ngrid,sizeof(float)),
        gridFrequency(d, 2*Ngrid_complex, sizeof(deviceComplex)),
        imageGPU(d, Nimage, sizeof(uint8_t)),
        red(d, height*width, sizeof(float)),
        green(d, height*width, sizeof(float)),
        blue(d, height*width, sizeof(float)),
        image(Nimage),
        parameterSet_deviceCopy(d, 1, sizeof(DeviceParameterSet<float, deviceComplex>))
        {
                sCPU->initializeDeviceParameters(&parameterSet);
                sCPU->fillRotationMatricies(&parameterSet);
                sCPU->finishConfiguration(&parameterSet);
                parentDevice->deviceMemcpy(parameterSet_deviceCopy.device_ptr(), &parameterSet, sizeof(DeviceParameterSet<float, deviceComplex>), CopyType::ToDevice);

        }

    void syncImages(std::vector<uint8_t>* target){
        if(target == nullptr) return;
        target->resize(Nimage);
        parentDevice->deviceMemcpy(
            target->data(),
            imageGPU.device_ptr(),
            Nimage,
            CopyType::ToHost);
    }
    void syncImages(){
        image.resize(Nimage);
        parentDevice->deviceMemcpy(
            image.data(),
            imageGPU.device_ptr(),
            Nimage,
            CopyType::ToHost);
    }



    void fetchSim(SimulationParameterSet* sCPU, int64_t simIndex){
        parentDevice->deviceMemcpy(
            gridTimeSpace.device_ptr(),
            sCPU->ExtOut + 2*Ngrid*simIndex, 2 * Ngrid * sizeof(double),
            CopyType::ToDevice);
        parentDevice->deviceMemcpy(
            gridFrequency.device_ptr(),
            sCPU->EkwOut+ 2*Ngrid_complex*simIndex, 4 * Ngrid_complex * sizeof(double),
            CopyType::ToDevice);

    }

    void setImageDimensions(int64_t new_width, int64_t new_height){
        int64_t newNimage = new_width * new_height * 4;
        if(imageGPU.count < static_cast<std::size_t>(newNimage)){
            imageGPU.resize(newNimage);
            image.resize(newNimage);
            red.resize(newNimage);
            green.resize(newNimage);
            blue.resize(newNimage);
        }
        Nimage = newNimage;
        height = new_height;
        width = new_width;
    }

    void setSimulationDimensions(SimulationParameterSet* sCPU){
        if(Nt != sCPU->Ntime || Nx != sCPU->Nspace || Ny != sCPU->Nspace2){
            Nt = sCPU->Ntime;
            Nx = sCPU->Nspace;
            Ny = sCPU->Nspace2;
            Ngrid = sCPU->Ngrid;
            Ngrid_complex = sCPU->NgridC;
            gridTimeSpace.resize(2 * Ngrid);
            gridFrequency.resize(2 * Ngrid_complex);
            sCPU->initializeDeviceParameters(&parameterSet);
            sCPU->fillRotationMatricies(&parameterSet);
            sCPU->finishConfiguration(&parameterSet);
            parentDevice->deviceMemcpy(parameterSet_deviceCopy.device_ptr(), &parameterSet, sizeof(DeviceParameterSet<float, deviceComplex>), CopyType::ToDevice);
        }
    }
};

template <typename deviceFP, typename deviceComplex>
struct UPPEAllocation{
    bool hasPlasma = false;
    bool isCylindric = false;
    int64_t beamExpansionFactor = 1;
    int64_t Ngrid = 0;
    int64_t Ntime = 0;
    int64_t Nfreq = 0;
    int64_t Ngrid_complex = 0;
    LWEDevice* parentDevice;
    LWEBuffer<deviceComplex> workspace;
    LWEBuffer<deviceFP> gridETime;
    LWEBuffer<deviceFP> gridPolarizationTime;
    LWEBuffer<deviceComplex> gridEFrequency;
    LWEBuffer<deviceComplex> gridEFrequencyNext;
    LWEBuffer<deviceComplex> gridPropagationFactor;
    LWEBuffer<deviceComplex> gridPolarizationFactor;
    LWEBuffer<deviceFP> gridBiaxialDelta;
    LWEBuffer<deviceComplex> gridPropagationFactorRho;
    LWEBuffer<deviceFP> gridRadialLaplacian;
    LWEBuffer<deviceComplex> k;
    LWEBuffer<deviceComplex> chiLinear;
    LWEBuffer<deviceFP> inverseChiLinear;
    LWEBuffer<deviceFP> fieldFactor;
    LWEBuffer<deviceFP> expGammaT;
    DeviceParameterSet<deviceFP, deviceComplex> parameterSet;
    LWEBuffer<DeviceParameterSet<deviceFP, deviceComplex>> parameterSet_deviceCopy;

    UPPEAllocation(){}

    UPPEAllocation(LWEDevice* d, SimulationParameterSet* sCPU) :
    hasPlasma(sCPU->nonlinearAbsorptionStrength > 0.0 || sCPU->startingCarrierDensity > 0.0),
    isCylindric(sCPU->isCylindric),
    beamExpansionFactor(1 + isCylindric + 2 * isCylindric * hasPlasma),
    Ngrid(sCPU->Ngrid),
    Ntime(sCPU->Ntime),
    Nfreq(sCPU->Nfreq),
    Ngrid_complex(sCPU->NgridC),
    parentDevice(d),
    workspace(d, beamExpansionFactor * 2 * Ngrid_complex, sizeof(deviceComplex)),
    gridETime(d, 2 * Ngrid, sizeof(deviceFP)),
    gridPolarizationTime(d, 2 * Ngrid, sizeof(deviceFP)),
    gridEFrequency(d, 2 * Ngrid_complex, sizeof(deviceComplex)),
    gridEFrequencyNext(d, 2 * Ngrid_complex, sizeof(deviceComplex)),
    gridPropagationFactor(d, 2 * Ngrid_complex, sizeof(deviceComplex)),
    gridPolarizationFactor(d, 2 * Ngrid_complex, sizeof(deviceComplex)),
    gridBiaxialDelta(d, Ngrid_complex, sizeof(deviceComplex)),
    gridPropagationFactorRho(d, isCylindric * 4 * Ngrid_complex, sizeof(deviceComplex)),
    gridRadialLaplacian(d, isCylindric * beamExpansionFactor * 2 * Ngrid, sizeof(deviceComplex)),
    k(d, 2 *Ngrid_complex, sizeof(deviceComplex)),
    chiLinear(d, 2 * Nfreq, sizeof(deviceComplex)),
    inverseChiLinear(d, 2 * Nfreq, sizeof(deviceFP)),
    fieldFactor(d, 2 * Nfreq, sizeof(deviceFP)),
    expGammaT(d, 2 * Ntime, sizeof(double)),
    parameterSet_deviceCopy(d, 1, sizeof(DeviceParameterSet<deviceFP, deviceComplex>))
    {
        sCPU->initializeDeviceParameters(&parameterSet);
        parameterSet.workspace1 = workspace.device_ptr();
        parameterSet.gridETime1 = gridETime.device_ptr();
        parameterSet.gridPolarizationTime1 = gridPolarizationTime.device_ptr();
        parameterSet.gridEFrequency1 = gridEFrequency.device_ptr();
        parameterSet.gridEFrequency1Next1 = gridEFrequencyNext.device_ptr();
        parameterSet.gridPropagationFactor1 = gridPropagationFactor.device_ptr();
        parameterSet.gridPolarizationFactor1 = gridPolarizationFactor.device_ptr();
        parameterSet.gridBiaxialDelta = gridBiaxialDelta.device_ptr();
        parameterSet.gridPropagationFactor1Rho1 = gridPropagationFactorRho.device_ptr();
        parameterSet.gridRadialLaplacian1 = gridRadialLaplacian.device_ptr();
        parameterSet.k1 = k.device_ptr();
        parameterSet.chiLinear1 = chiLinear.device_ptr();
        parameterSet.inverseChiLinear1 = inverseChiLinear.device_ptr();
        parameterSet.fieldFactor1 = fieldFactor.device_ptr();
        parameterSet.expGammaT = expGammaT.device_ptr();
        sCPU->fillRotationMatricies(&parameterSet);
        std::vector<deviceFP> expGammaTCPU(2 * Ntime);
		for (int64_t i = 0; i < Ntime; ++i) {
			expGammaTCPU[i] = static_cast<deviceFP>(exp(sCPU->tStep * i * sCPU->drudeGamma));
			expGammaTCPU[i + sCPU->Ntime] = static_cast<deviceFP>(exp(-sCPU->tStep * i * sCPU->drudeGamma));
		}
        parentDevice->deviceMemcpy(expGammaT.device_ptr(), expGammaTCPU.data(), 2 * sizeof(deviceFP) * Ntime, CopyType::ToDevice);
        sCPU->finishConfiguration(&parameterSet);
        parentDevice->deviceMemcpy(parameterSet_deviceCopy.device_ptr(), &parameterSet, sizeof(DeviceParameterSet<deviceFP, deviceComplex>), CopyType::ToDevice);
    }

    void zero_initialize_grids(){
        workspace.initialize_to_zero();
        gridETime.initialize_to_zero();
        gridPolarizationTime.initialize_to_zero();
        gridEFrequency.initialize_to_zero();
        gridEFrequencyNext.initialize_to_zero();
        gridPropagationFactor.initialize_to_zero();
        gridPropagationFactorRho.initialize_to_zero();
        gridPolarizationFactor.initialize_to_zero();
        gridBiaxialDelta.initialize_to_zero();
        gridRadialLaplacian.initialize_to_zero();
        k.initialize_to_zero();
        chiLinear.initialize_to_zero();
        inverseChiLinear.initialize_to_zero();
        fieldFactor.initialize_to_zero();
    }
    void changeExpansionFactor(bool newIsCylindric, bool newHasPlasma){
        beamExpansionFactor = 1 + newIsCylindric + 2 * newIsCylindric * newHasPlasma;
        isCylindric = newIsCylindric;
        hasPlasma = newHasPlasma;
        workspace.resize(beamExpansionFactor * 2 * Ngrid_complex);
        gridRadialLaplacian.resize(isCylindric * beamExpansionFactor * 2 * Ngrid);
        parameterSet.workspace1 = workspace.device_ptr();
        parameterSet.gridRadialLaplacian1 = gridRadialLaplacian.device_ptr();
    }
    void useNewParameterSet(SimulationParameterSet* sCPU){
        bool newSetHasPlasma = ((sCPU->nonlinearAbsorptionStrength != 0.0) || sCPU->startingCarrierDensity != 0.0);
        bool newSetIsCylindric = sCPU->isCylindric;
        bool plasmaMismatch = hasPlasma != newSetHasPlasma;
        bool symmetryMismatch = isCylindric != newSetIsCylindric;
        bool timeDifference = Ntime != sCPU->Ntime;
        bool sizeDifference = Ngrid != sCPU->Ngrid;

        if(plasmaMismatch || symmetryMismatch){
            changeExpansionFactor(newSetIsCylindric, newSetHasPlasma);
		}

        if(timeDifference || sizeDifference){
            throw std::runtime_error("New parameter set doesn't match grid shape of existing one!");
        }

        zero_initialize_grids();
        sCPU->initializeDeviceParameters(&parameterSet);
        sCPU->fillRotationMatricies(&parameterSet);

        std::vector<deviceFP> expGammaTCPU(2 * Ntime);
        for (int64_t i = 0; i < Ntime; ++i) {
            expGammaTCPU[i] = static_cast<deviceFP>(exp(sCPU->tStep * i * sCPU->drudeGamma));
            expGammaTCPU[i + Ntime] = static_cast<deviceFP>(exp(-sCPU->tStep * i * sCPU->drudeGamma));
        }
        parentDevice->deviceMemcpy(expGammaT.device_ptr(), expGammaTCPU.data(), 2 * sizeof(deviceFP) * Ntime, CopyType::ToDevice);
        sCPU->finishConfiguration(&parameterSet);
        parentDevice->deviceMemcpy(parameterSet_deviceCopy.device_ptr(), &parameterSet, sizeof(DeviceParameterSet<deviceFP, deviceComplex>), CopyType::ToDevice);
    }
};

enum class VisualizationType{
    beamFalseColor,
    farFieldFalseColor,
    beamPower
};

enum class CoordinateMode{
    cartesian2D,
    radialSymmetry,
    cartesian3D,
    FDTD2D,
    FDTD3D
};

struct VisualizationConfig{
    SimulationParameterSet* sCPU;
    VisualizationType type;
    float amplification = 1.0f;
    float dt = 0.0f;
    float dx = 0.0f;
    float dy = 0.0f;
    float df = 0.0f;
    float dk = 0.0f;
    float maxAngle = 1.0f;
    float dTheta = 0.01f;
    int64_t Nx = 0;
    int64_t Ny = 0;
    int64_t Nt = 0;
    int64_t Nf = 0;
    int64_t Ngrid = 0;
    int64_t Ngrid_complex = 0;
    int64_t Nsims = 1;
    int64_t Nsims2 = 1;
    int64_t simIndex = 0;
    int width = 0;
    int height = 0;
    CoordinateMode mode = CoordinateMode::cartesian2D;
    float red_f0 = 440e12f;
    float red_sigma = 50e12f;
    float red_amplitude = 1.0f;
    float green_f0 = 550e12f;
    float green_sigma = 50e12f;
    float green_amplitude = 1.0f;
    float blue_f0 = 650e12f;
    float blue_sigma = 50e12f;
    float blue_amplitude = 1.0f;
    bool rotate2D = false;
    std::vector<uint8_t>* result_pixels = nullptr;
    VisualizationConfig(SimulationParameterSet* sCPU_in, VisualizationType type_in) :
        sCPU(sCPU_in),
        type(type_in),
        dt(sCPU->tStep),
        dx(sCPU->rStep),
        dy(dx),
        df(sCPU->fStep),
        dk(sCPU->kStep),
        Nx(sCPU->Nspace),
        Ny(sCPU->Nspace2),
        Nt(sCPU->Ntime),
        Nf(sCPU->Nfreq),
        Ngrid(sCPU->Ngrid),
        Ngrid_complex(sCPU->NgridC),
        Nsims(sCPU->Nsims),
        Nsims2(sCPU->Nsims2),
        width(Nx),
        height(Nx),
        mode(static_cast<CoordinateMode>(sCPU->symmetryType)){}
};

int				loadFrogSpeck(const LoadedInputData& frogFilePath, std::complex<double>* Egrid, const int64_t Ntime, const double fStep, const double gateLevel);
int             loadWaveformFile(const LoadedInputData& waveformFile, std::complex<double>* outputGrid, const int64_t Ntime, const double fStep);
int             loadSavedGridFile(const LoadedInputData& file, std::vector<double>& outputGrid, int64_t Ngrid);
int             loadSavedGridFileMultiple(const LoadedInputData& file, std::vector<double>& outputGrid, int64_t Ngrid, int64_t Nsims);
