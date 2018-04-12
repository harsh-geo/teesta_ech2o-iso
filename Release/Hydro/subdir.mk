################################################################################
# Automatically-generated file. Do not edit!
################################################################################

# Add inputs and outputs from these tool invocations to the build variables 
CPP_SRCS += \
../Hydro/CalcCatchArea.cpp \
../Hydro/CalcFieldCapacity.cpp \
../Hydro/CalcInitialStreamStorage.cpp \
../Hydro/CalcSoilResist.cpp \
../Hydro/CalculateForestGrowth.cpp \
../Hydro/CanopyInterception.cpp \
../Hydro/Exfiltration.cpp \
../Hydro/GWrouting.cpp \
../Hydro/Infilt_GreenAmpt.cpp \
../Hydro/KinematicWave.cpp \
../Hydro/SnowOutputPhase.cpp \
../Hydro/SoilEvapotranspiration.cpp \
../Hydro/SoilWaterRedistribution.cpp \
../Hydro/SolveCanopyFluxes.cpp \
../Hydro/SolveSurfaceEnergyBalance.cpp \
../Hydro/UpdateSnowPack.cpp 

OBJS += \
./Hydro/CalcCatchArea.o \
./Hydro/CalcFieldCapacity.o \
./Hydro/CalcInitialStreamStorage.o \
./Hydro/CalcSoilResist.o \
./Hydro/CalculateForestGrowth.o \
./Hydro/CanopyInterception.o \
./Hydro/Exfiltration.o \
./Hydro/GWrouting.o \
./Hydro/Infilt_GreenAmpt.o \
./Hydro/KinematicWave.o \
./Hydro/SnowOutputPhase.o \
./Hydro/SoilEvapotranspiration.o \
./Hydro/SoilWaterRedistribution.o \
./Hydro/SolveCanopyFluxes.o \
./Hydro/SolveSurfaceEnergyBalance.o \
./Hydro/UpdateSnowPack.o 

CPP_DEPS += \
./Hydro/CalcCatchArea.d \
./Hydro/CalcFieldCapacity.d \
./Hydro/CalcInitialStreamStorage.d \
./Hydro/CalcSoilResist.d \
./Hydro/CalculateForestGrowth.d \
./Hydro/CanopyInterception.d \
./Hydro/Exfiltration.d \
./Hydro/GWrouting.d \
./Hydro/Infilt_GreenAmpt.d \
./Hydro/KinematicWave.d \
./Hydro/SnowOutputPhase.d \
./Hydro/SoilEvapotranspiration.d \
./Hydro/SoilWaterRedistribution.d \
./Hydro/SolveCanopyFluxes.d \
./Hydro/SolveSurfaceEnergyBalance.d \
./Hydro/UpdateSnowPack.d 


# Each subdirectory must supply rules for building sources it contributes
Hydro/%.o: ../Hydro/%.cpp
	@echo 'Building file: $<'
	@echo 'Invoking: GCC C++ Compiler'
	g++ -DCPU_LITTLE_ENDIAN -I"/Users/marcomaneta/Documents/workspace/ech2o/includes" -I/Users/marcomaneta/Downloads/boost_1_63_0 -O3 -Wall -c -fmessage-length=0 -fopenmp -MMD -MP -MF"$(@:%.o=%.d)" -MT"$(@)" -o "$@" "$<"
	@echo 'Finished building: $<'
	@echo ' '


