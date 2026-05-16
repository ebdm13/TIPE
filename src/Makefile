echo:
	gcc utils.c echo.c -o echo_sim -lm -lsndfile -g

ks:
	gcc utils.c eks.c -o eks -lsndfile -lfftw3f -O3

test_conv:
	gcc utils.c test_convolve.c -o test_conv -lm -lsndfile -lfftw3f -g

simulation:
	gcc utils.c simulation.c -o simu -lm -lsndfile -lfftw3f -g -O3 -march=native -ffast-math

guitare:
	gcc utils.c guitare.c -o guitare -lm -lsndfile -lfftw3f -O3 -march=native -ffast-math
