################################################################################
# Automatically-generated file. Do not edit!
################################################################################

# Add inputs and outputs from these tool invocations to the build variables 
CPP_SRCS += \
../wrappers/CalculateBudgets.cpp \
../wrappers/CreateWorld.cpp \
../wrappers/CrunchWorld.cpp \
../wrappers/Report2files.cpp \
../wrappers/Report2ncfiles.cpp \
../wrappers/Report2screen.cpp \
../wrappers/SolveTimeStep.cpp \
../wrappers/Splash.cpp \
../wrappers/globals.cpp 

OBJS += \
./wrappers/CalculateBudgets.o \
./wrappers/CreateWorld.o \
./wrappers/CrunchWorld.o \
./wrappers/Report2files.o \
./wrappers/Report2ncfiles.o \
./wrappers/Report2screen.o \
./wrappers/SolveTimeStep.o \
./wrappers/Splash.o \
./wrappers/globals.o 

CPP_DEPS += \
./wrappers/CalculateBudgets.d \
./wrappers/CreateWorld.d \
./wrappers/CrunchWorld.d \
./wrappers/Report2files.d \
./wrappers/Report2ncfiles.d \
./wrappers/Report2screen.d \
./wrappers/SolveTimeStep.d \
./wrappers/Splash.d \
./wrappers/globals.d 


# Each subdirectory must supply rules for building sources it contributes
wrappers/%.o: ../wrappers/%.cpp
	@echo 'Building file: $<'
	@echo 'Invoking: GCC C++ Compiler'
	g++-10 -DCPU_LITTLE_ENDIAN -I"../includes" -O3 -Wall -c -fmessage-length=0 -fopenmp -MMD -MP -MF"$(@:%.o=%.d)" -MT"$(@)" -o "$@" "$<"
	@echo 'Finished building: $<'
	@echo ' '


