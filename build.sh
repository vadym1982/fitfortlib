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

gfortran -o ./run/fit_line_test ./examples/fit_line_test.f90 ./build/fitfortlib.a ${NUMFORTLIB_PATH}/numfortlib.a \
  -I./build -I${NUMFORTLIB_PATH} -llapack

gfortran -o ./run/fit_line2d_test ./examples/fit_line2d_test.f90 ./build/fitfortlib.a ${NUMFORTLIB_PATH}/numfortlib.a \
  -I./build -I${NUMFORTLIB_PATH} -llapack

gfortran -o ./run/fit_circle_test ./examples/fit_circle_test.f90 ./build/fitfortlib.a ${NUMFORTLIB_PATH}/numfortlib.a \
  -I./build -I${NUMFORTLIB_PATH} -llapack

gfortran -o ./run/fit_ellipse_test ./examples/fi32.
63t_ellipse_test.f90 ./build/fitfortlib.a ${NUMFORTLIB_PATH}/numfortlib.a \
  -I./build -I${NUMFORTLIB_PATH} -llapack

${PYTHON_VERSION} -m numpy.f2py -c ./python/fitting.pyf ./build/fitfortlib.a ${NUMFORTLIB_PATH}/numfortlib.a -I/${NUMFORTLIB_PATH} -I./build -llapack
mv fitting.*.so ${TARGET_SO_DIR}

${PYTHON_VERSION} -m numpy.f2py -c ./python/generators.pyf ./build/fitfortlib.a ${NUMFORTLIB_PATH}/numfortlib.a -I/${NUMFORTLIB_PATH} -I./build
mv generators.*.so ${TARGET_SO_DIR}

${PYTHON_VERSION} -m numpy.f2py -c ./python/fitting_ransac.pyf ./build/fitfortlib.a ${NUMFORTLIB_PATH}/numfortlib.a -I/${NUMFORTLIB_PATH} -I./build
mv fitting_ransac.*.so ${TARGET_SO_DIR}