

/* $Name: fa35_01_05 $ - $Id: pthr_subs.h,v 1.1.1.1.30.1 2007/02/23 22:56:26 wrp Exp $ */


#include <pthread.h>

/* error macro for thread calls */

#define check(status,string) \
   if (status != 0) {fprintf(stderr,string); \
     fprintf(stderr,"%s\n",strerror(status)); } /* error macro */

/*
#define check(status,string) \
     if (status == -1) perror(string)  */ /* error macro for thread calls */


#ifndef XTERNAL
pthread_t threads[MAX_WORKERS];

/* reader stuff */

pthread_mutex_t reader_mutex;      /* empty buffer pointer structure lock */
pthread_cond_t reader_cond_var;    /* condition variable for reader */

pthread_mutex_t worker_mutex;      /* full buffer pointer structure lock */
pthread_cond_t worker_cond_var;    /* condition variable for workers */

/* condition variable stuff */

pthread_mutex_t start_mutex;       /* start-up synchronisation lock */
pthread_cond_t start_cond_var;     /* start-up synchronisation condition variable */

#else
extern pthread_t threads[];

/* mutex stuff */

extern pthread_mutex_t reader_mutex;
extern pthread_mutex_t worker_mutex;

/* condition variable stuff */

extern pthread_cond_t reader_cond_var;
extern pthread_cond_t worker_cond_var;

extern pthread_mutex_t start_mutex;
extern pthread_cond_t start_cond_var;
extern int start_thread;

#endif
