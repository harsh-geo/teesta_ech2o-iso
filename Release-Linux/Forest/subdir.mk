################################################################################
# Automatically-generated file. Do not edit!
################################################################################

# Add inputs and outputs from these tool invocations to the build variables
CPP_SRCS += \
../Forest/AdvanceVegForcing.cpp \
../Forest/CalculateCanopyConduct.cpp \
../Forest/CreateGrids.cpp \
../Forest/GrowForest.cpp \
../Forest/GrowGrass.cpp \
../Forest/GrowGrassLAI.cpp \
../Forest/GrowLAI.cpp \
../Forest/GrowRoots.cpp \
../Forest/GrowStem.cpp \
../Forest/GrowTrees.cpp \
../Forest/InitiateVegForcing.cpp \
../Forest/LatHeatCanopy.cpp \
../Forest/MapGetters.cpp \
../Forest/NetRadCanopy.cpp \
../Forest/NoSperryEnergyWaterBalance.cpp \
../Forest/SensHeatCanopy.cpp \
../Forest/SetSpeciesParameters.cpp \
../Forest/SetSpeciesStateVars.cpp \
../Forest/SetSpeciesStateVarsMaps.cpp \
../Forest/SolveCanopyEnergyBalance.cpp  \
../Forest/UpdateVegForcing.cpp

OBJS += \
./Forest/AdvanceVegForcing.o \
./Forest/CalculateCanopyConduct.o \
./Forest/CreateGrids.o \
./Forest/GrowForest.o \
./Forest/GrowGrass.o \
./Forest/GrowGrassLAI.o \
./Forest/GrowLAI.o \
./Forest/GrowRoots.o \
./Forest/GrowStem.o \
./Forest/GrowTrees.o \
./Forest/InitiateVegForcing.o \
./Forest/LatHeatCanopy.o \
./Forest/MapGetters.o \
./Forest/NetRadCanopy.o \
./Forest/NoSperryEnergyWaterBalance.o \
./Forest/SensHeatCanopy.o \
./Forest/SetSpeciesParameters.o \
./Forest/SetSpeciesStateVars.o \
./Forest/SetSpeciesStateVarsMaps.o \
./Forest/SolveCanopyEnergyBalance.o \
./Forest/UpdateVegForcing.o

CPP_DEPS += \
./Forest/AdvanceVegForcing.d \
./Forest/CalculateCanopyConduct.d \
./Forest/CreateGrids.d \
./Forest/GrowForest.d \
./Forest/GrowGrass.d \
./Forest/GrowGrassLAI.d \
./Forest/GrowLAI.d \
./Forest/GrowRoots.d \
./Forest/GrowStem.d \
./Forest/GrowTrees.d \
./Forest/InitiateVegForcing.d \
./Forest/LatHeatCanopy.d \
./Forest/MapGetters.d \
./Forest/NetRadCanopy.d \
./Forest/NoSperryEnergyWaterBalance.d \
./Forest/SensHeatCanopy.d \
./Forest/SetSpeciesParameters.d \
./Forest/SetSpeciesStateVars.d \
./Forest/SetSpeciesStateVarsMaps.d \
./Forest/SolveCanopyEnergyBalance.d \
./Forest/UpdateVegForcing.d


# Each subdirectory must supply rules for building sources it contributes
Forest/%.o: ../Forest/%.cpp
	@echo 'Building file: $<'
	@echo 'Invoking: GCC C++ Compiler'
	g++ -DCPU_LITTLE_ENDIAN -I"../includes" -O3 -Wall -c -fmessage-length=0 -fopenmp -MMD -MP -MF"$(@:%.o=%.d)" -MT"$(@)" -o "$@" "$<"
	@echo 'Finished building: $<'
	@echo ' '
