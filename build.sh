. ./.env
echo "numfortlib path: "${NUMFORTLIB_PATH}

mkdir build
cd build

gfortran -c \
  ../src/interfaces.f90 \
  ../src/fitutils.f90 \
  ../src/fitting.f90 \
  ../src/estimators.f90 \
  ../src/ransac_regressor.f90 \
  ../src/fitting_ransac.f90 \
  ../examples/generators.f90 \
  ../examples/plotting.f90 \
  -I/${NUMFORTLIB_PATH} -fPIC -O3 -ffast-math

ar -r fitfortlib.a *.o
cd ../
mkdir run

PROJECT_ROOT=$(pwd)

gfortran -o ./run/fit_line_test ./examples/fit_line_test.f90 ./build/fitfortlib.a ${NUMFORTLIB_PATH}/numfortlib.a \
  -I./build -I${NUMFORTLIB_PATH} -llapack

gfortran -o ./run/fit_line2d_test ./examples/fit_line2d_test.f90 ./build/fitfortlib.a ${NUMFORTLIB_PATH}/numfortlib.a \
  -I./build -I${NUMFORTLIB_PATH} -llapack

gfortran -o ./run/fit_circle_test ./examples/fit_circle_test.f90 ./build/fitfortlib.a ${NUMFORTLIB_PATH}/numfortlib.a \
  -I./build -I${NUMFORTLIB_PATH} -llapack

gfortran -o ./run/fit_ellipse_test ./examples/fit_ellipse_test.f90 ./build/fitfortlib.a ${NUMFORTLIB_PATH}/numfortlib.a \
  -I./build -I${NUMFORTLIB_PATH} -llapack

# Fitting
${PYTHON_VERSION} -m numpy.f2py -c ./python/fitting.pyf \
  "${PROJECT_ROOT}/build/fitfortlib.a" \
  "${NUMFORTLIB_PATH}/numfortlib.a" \
  -I"${NUMFORTLIB_PATH}" \
  -I"${PROJECT_ROOT}/build" \
  -llapack
mv fitting.*.so "${TARGET_SO_DIR}"

# Generators
${PYTHON_VERSION} -m numpy.f2py -c ./python/generators.pyf \
  "${PROJECT_ROOT}/build/fitfortlib.a" \
  "${NUMFORTLIB_PATH}/numfortlib.a" \
  -I"${NUMFORTLIB_PATH}" \
  -I"${PROJECT_ROOT}/build" \
  -llapack -lblas
mv generators.*.so "${TARGET_SO_DIR}"

# Fitting Ransac
${PYTHON_VERSION} -m numpy.f2py -c ./python/fitting_ransac.pyf \
  "${PROJECT_ROOT}/build/fitfortlib.a" \
  "${NUMFORTLIB_PATH}/numfortlib.a" \
  -I"${NUMFORTLIB_PATH}" \
  -I"${PROJECT_ROOT}/build" \
  -llapack -lblas
mv fitting_ransac.*.so "${TARGET_SO_DIR}"