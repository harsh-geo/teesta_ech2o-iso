################################################################################
# Automatically-generated file. Do not edit!
################################################################################

# Add inputs and outputs from these tool invocations to the build variables 
CPP_SRCS += \
../Destructors/AtmosphDesctruct.cpp \
../Destructors/BasinDestruct.cpp \
../Destructors/ForestDestruct.cpp \
../Destructors/GroveDestruct.cpp 

OBJS += \
./Destructors/AtmosphDesctruct.o \
./Destructors/BasinDestruct.o \
./Destructors/ForestDestruct.o \
./Destructors/GroveDestruct.o 

CPP_DEPS += \
./Destructors/AtmosphDesctruct.d \
./Destructors/BasinDestruct.d \
./Destructors/ForestDestruct.d \
./Destructors/GroveDestruct.d 


# Each subdirectory must supply rules for building sources it contributes
Destructors/%.o: ../Destructors/%.cpp
	@echo 'Building file: $<'
	@echo 'Invoking: GCC C++ Compiler'
	g++ -DCPU_LITTLE_ENDIAN -I"/Users/marcomaneta/Documents/workspace/ech2o/includes" -I/Users/marcomaneta/Downloads/boost_1_63_0 -O3 -Wall -c -fmessage-length=0 -fopenmp -MMD -MP -MF"$(@:%.o=%.d)" -MT"$(@)" -o "$@" "$<"
	@echo 'Finished building: $<'
	@echo ' '


