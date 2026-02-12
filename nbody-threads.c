#include <stdlib.h>
#include <stdio.h>
#include <math.h>
#include <pthread.h> 

#define NUM_WORKERS 8
pthread_barrier_t GLOBAL_barrier; 

#define CONST_GravConstant 0.01
 
typedef struct{
	double x,y,z;
}vector;
 
int GLOBAL_numBodies=15; // default number of bodies
int GLOBAL_numSteps=30000; // default number of time steps (1 million)

int GLOBAL_windowWidth=800; // default window width is 800 pixels
int GLOBAL_windowHeight=800; // default window height is 800 pixels

double *GLOBAL_masses;
vector *GLOBAL_positions;
vector *GLOBAL_velocities;
vector *GLOBAL_accelerations;

//////////////////////////////////////////////////////////////////////// 
vector addVectors(vector a,vector b){
	vector c = {a.x+b.x,a.y+b.y,a.z+b.z};
 
	return c;
}

//////////////////////////////////////////////////////////////////////// 
vector scaleVector(double b,vector a){
	vector c = {b*a.x,b*a.y,b*a.z};
 
	return c;
}
 
////////////////////////////////////////////////////////////////////////
vector subtractVectors(vector a,vector b){
	vector c = {a.x-b.x,a.y-b.y,a.z-b.z};
 
	return c;
}

////////////////////////////////////////////////////////////////////////
double mod(vector a){
	return sqrt(a.x*a.x + a.y*a.y + a.z*a.z);
}

////////////////////////////////////////////////////////////////////////
void initSystemFromRandom(){
	int i;		

	GLOBAL_masses = (double*)malloc(GLOBAL_numBodies*sizeof(double));
	GLOBAL_positions = (vector*)malloc(GLOBAL_numBodies*sizeof(vector));
	GLOBAL_velocities = (vector*)malloc(GLOBAL_numBodies*sizeof(vector));
	GLOBAL_accelerations = (vector*)malloc(GLOBAL_numBodies*sizeof(vector));
 
	for(i=0;i<GLOBAL_numBodies;i++){
		GLOBAL_masses[i]=rand()%GLOBAL_numBodies;
		GLOBAL_positions[i].x=rand()%GLOBAL_windowWidth;
		GLOBAL_positions[i].y=rand()%GLOBAL_windowHeight;
		GLOBAL_positions[i].z=0;
		GLOBAL_velocities[i].x=GLOBAL_velocities[i].y=GLOBAL_velocities[i].z=0;
	}
}

////////////////////////////////////////////////////////////////////////
void showSystem(){
	int i;

	for(i=0;i<GLOBAL_numBodies;i++) {
		fprintf(stderr,"Body %d : %lf\t%lf\t%lf\t|\t%lf\t%lf\t%lf\n",i,\
		GLOBAL_positions[i].x,GLOBAL_positions[i].y,GLOBAL_positions[i].z,\
		GLOBAL_velocities[i].x,GLOBAL_velocities[i].y,GLOBAL_velocities[i].z);
	}
}

////////////////////////////////////////////////////////////////////////
void validateSystem(){
	int i;
	
	for(i=0;i<GLOBAL_numBodies;i++) {
		if (isnan(GLOBAL_positions[i].x) || isnan(GLOBAL_positions[i].y) || isnan(GLOBAL_positions[i].z) || \
		    isnan(GLOBAL_velocities[i].x) || isnan(GLOBAL_velocities[i].y) || isnan(GLOBAL_velocities[i].z) ) {
			fprintf(stderr,"NAN Body %d : %lf\t%lf\t%lf\t|\t%lf\t%lf\t%lf\n",i,\
			GLOBAL_positions[i].x,GLOBAL_positions[i].y,GLOBAL_positions[i].z,\
			GLOBAL_velocities[i].x,GLOBAL_velocities[i].y,GLOBAL_velocities[i].z);
			exit(1);
		}
	}
}

//////////////////////////////////////////////////////////////////////// 
void computeAccelerations(int start, int end){
    int i, j;
    double pow_result, mod_result;
    
    for(i = start; i < end; i++){
        GLOBAL_accelerations[i].x = 0; 
        GLOBAL_accelerations[i].y = 0; 
        GLOBAL_accelerations[i].z = 0;
        
        for(j = 0; j < GLOBAL_numBodies; j++){
            if(i != j){

				//New mod() function
				mod_result = mod(subtractVectors(GLOBAL_positions[i],GLOBAL_positions[j]));

				
				pow_result = mod_result * mod_result * mod_result;

                GLOBAL_accelerations[i] = 
				addVectors(
                    GLOBAL_accelerations[i],
                    scaleVector(
                        CONST_GravConstant * GLOBAL_masses[j] / pow_result,
                        subtractVectors(GLOBAL_positions[j], GLOBAL_positions[i])
                    )
                );
            }
        }
    }
}
//////////////////////////////////////////////////////////////////////// 
void computeVelocities(){
	int i;

	for(i=0;i<GLOBAL_numBodies;i++)
		GLOBAL_velocities[i] = addVectors(GLOBAL_velocities[i],GLOBAL_accelerations[i]);
}

//////////////////////////////////////////////////////////////////////// 
void computePositions(){
	int i;

	for(i=0;i<GLOBAL_numBodies;i++)
		GLOBAL_positions[i] = addVectors(GLOBAL_positions[i],addVectors(GLOBAL_velocities[i],scaleVector(0.5,GLOBAL_accelerations[i])));
}

////////////////////////////////////////////////////////////////////////
void resolveCollisions(){
	int i,j;

	for(i=0;i<GLOBAL_numBodies-1;i++)
		for(j=i+1;j<GLOBAL_numBodies;j++){
			if(GLOBAL_positions[i].x==GLOBAL_positions[j].x && GLOBAL_positions[i].y==GLOBAL_positions[j].y && GLOBAL_positions[i].z==GLOBAL_positions[j].z){
				vector temp = GLOBAL_velocities[i];
				GLOBAL_velocities[i] = GLOBAL_velocities[j];
				GLOBAL_velocities[j] = temp;
			}
		}
}


//////////////////////////////////////////////////////////////////////// 
void *simulateSystem(void *arg) {
	long worker_id = (long)arg;
	int i;

	// 1. Calculate work chunk for this thread
    int work_size = GLOBAL_numBodies / NUM_WORKERS;
    int start = worker_id * work_size;
    int end = (worker_id + 1) * work_size;
    
    if (worker_id == NUM_WORKERS - 1) {
        end = GLOBAL_numBodies;
    }

	for(i=0;i<GLOBAL_numSteps;i++){
		//printf("%d\n", i);			

		computeAccelerations(start, end);
		pthread_barrier_wait(&GLOBAL_barrier); // Synchronize threads before proceeding
		if (worker_id == 0) {
			computePositions();
			computeVelocities();
      resolveCollisions();
      validateSystem(); 
    }
		pthread_barrier_wait(&GLOBAL_barrier);
	}
}

////////////////////////////////////////////////////////////////////////
int main(int argC,char* argV[])
{
	const unsigned int randSeed=10; // default value; do not change
				
	if (argC>=3) {		
		GLOBAL_numBodies=atoi(argV[1]);
		GLOBAL_numSteps=atoi(argV[2]);
		
		if(argC>=5) {
			GLOBAL_windowWidth=atoi(argV[3]);
			GLOBAL_windowHeight=atoi(argV[4]);
		}
	}
	else if (argC!=1) {
		printf("Usage : %s [numBodies numSteps [windowWidth windowHeight]]\n",argV[0]);
		exit(1);
	}
		
	srand(randSeed);
	initSystemFromRandom();
	//showSystem();

    pthread_t threads[NUM_WORKERS];

    pthread_barrier_init(&GLOBAL_barrier, NULL, NUM_WORKERS);

    // Create Threads
    for (long i = 0; i < NUM_WORKERS; i++) {
        pthread_create(&threads[i], NULL, simulateSystem, (void*)i);
    }
	// Join Threads
    for (int i = 0; i < NUM_WORKERS; i++) {
        pthread_join(threads[i], NULL);
    }

    pthread_barrier_destroy(&GLOBAL_barrier);


    showSystem();
    return 0;
}
 
