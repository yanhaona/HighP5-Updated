/*
==================================================
October 13, 2014
Author: Andrew Grimshaw
Purpose: Implement Barriers an other synchronization mechanisms required for IT.
Copyright 2015 by Andrew Grimshaw

==================================================

*/
#include <stdio.h>
#include <pthread.h>
#include <semaphore.h>
#include <math.h>
#include <atomic>
#include <chrono>

#include "sync.h"

namespace {
std::atomic<long long> syncWaitNanoseconds(0);

void recordSyncWait(const std::chrono::steady_clock::time_point& start,
			const std::chrono::steady_clock::time_point& end) {
	const long long nanoseconds = std::chrono::duration_cast<std::chrono::nanoseconds>(end - start).count();
	syncWaitNanoseconds.fetch_add(nanoseconds, std::memory_order_relaxed);
}
}


Barrier::Barrier(int size) {
	pthread_barrier_init(&pbarrier, NULL, size);
	/*
        _size=size;
        _count=size;
        sem_init(&mutex,0,1);   	// init to 1
        sem_init(&throttle,0,0);        // init to 0
        sem_init(&waitq,0,0);   	// init to 0
	*/
}

void Barrier::wait() {
	pthread_barrier_wait(&pbarrier);
	/*
	sem_wait(&mutex);	// Make sure only one in at a  time
	_count--;
	if (_count==0 ) {
		// Time to wake everyone up
		for (int i=1;i<_size;i++) {
			sem_post(&waitq);	// Wake up another waiter
			sem_wait(&throttle);	// Wait for the waiter to awaken and signal me.
		}
		_count=_size;		// Reset the counter
		sem_post(&mutex);	// Release the mutex
	}
	else {
		// Block myself, but first release mutex
		sem_post(&mutex);	
		sem_wait(&waitq);	// Sleep
		sem_post(&throttle);	// wake up the releaser
	}
	*/
}


RS::RS(int size): b(size) {
	/*
	_size=size;
	_count=0;
	_gappers=0;
	_iteration=-1;
	sem_init(&mutex,0,1); 		// init to 1
	sem_init(&throttle,0,0);	// init to 0
	sem_init(&throttle2,0,0);	// init to 0
	sem_init(&waitq,0,0);		// init to 0
	*/
}


void RS::signal(int iteration) {
	const std::chrono::steady_clock::time_point start = std::chrono::steady_clock::now();
	b.wait();
	const std::chrono::steady_clock::time_point end = std::chrono::steady_clock::now();
	recordSyncWait(start, end);
} 

void RS::wait(int iteration) {
	const std::chrono::steady_clock::time_point start = std::chrono::steady_clock::now();
	b.wait();
	const std::chrono::steady_clock::time_point end = std::chrono::steady_clock::now();
	recordSyncWait(start, end);
}

void RS::resetTimingStatistics() {
	syncWaitNanoseconds.store(0, std::memory_order_relaxed);
}

double RS::getAccumulatedWaitThreadSeconds() {
	return static_cast<double>(syncWaitNanoseconds.load(std::memory_order_relaxed)) / 1000000000.0;
}

