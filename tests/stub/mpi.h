// mpi.h (STUB) - APENAS para smoke test de compilacao/execucao com 1 processo.
// NAO e uma implementacao de MPI. Em 1 processo nao ha vizinhos (tudo PROC_NULL),
// entao as rotinas de comunicacao ponto-a-ponto nunca sao chamadas; coletivas e
// reducoes com 1 processo apenas copiam o dado. Use o OpenMPI de verdade para rodar
// com varios processos (ver Makefile / README).
#pragma once
#include <cstring>
#include <ctime>

typedef int MPI_Comm;
typedef int MPI_Request;
typedef int MPI_Datatype;
typedef int MPI_Op;
typedef struct { int dummy; } MPI_Status;

#define MPI_COMM_WORLD      0
#define MPI_PROC_NULL      (-1)
#define MPI_STATUSES_IGNORE ((MPI_Status*)0)
#define MPI_STATUS_IGNORE   ((MPI_Status*)0)

typedef long MPI_Aint;
#define MPI_MAX_PROCESSOR_NAME 256
#define MPI_ORDER_C    0
#define MPI_CHAR       1
#define MPI_INT32_T    4
#define MPI_INT64_T    88
#define MPI_INT        4
#define MPI_DOUBLE     8
#define MPI_LONG_LONG  88
#define MPI_LOR        1
#define MPI_MAX        2
#define MPI_SUM        3

static inline int mpi__tsize(MPI_Datatype t) {
    if (t == MPI_CHAR) return 1;
    if (t == MPI_INT) return 4;
    if (t == MPI_DOUBLE) return 8;
    if (t == MPI_LONG_LONG) return 8;
    return 1;
}

static inline int MPI_Init(int*, char***) { return 0; }
static inline int MPI_Finalize() { return 0; }
static inline int MPI_Comm_rank(MPI_Comm, int* r) { *r = 0; return 0; }
static inline int MPI_Comm_size(MPI_Comm, int* s) { *s = 1; return 0; }
static inline int MPI_Comm_free(MPI_Comm*) { return 0; }
static inline int MPI_Barrier(MPI_Comm) { return 0; }
static inline double MPI_Wtime() { return (double)clock() / CLOCKS_PER_SEC; }

static inline int MPI_Dims_create(int, int ndims, int* dims) {
    for (int i = 0; i < ndims; ++i) dims[i] = 1;   // 1 processo -> grade 1x1x1
    return 0;
}
static inline int MPI_Cart_create(MPI_Comm c, int, const int*, const int*, int, MPI_Comm* out) {
    *out = c; return 0;
}
static inline int MPI_Cart_coords(MPI_Comm, int, int ndims, int* co) {
    for (int i = 0; i < ndims; ++i) co[i] = 0;
    return 0;
}
static inline int MPI_Cart_shift(MPI_Comm, int, int, int* src, int* dst) {
    *src = MPI_PROC_NULL; *dst = MPI_PROC_NULL; return 0;   // sem vizinhos
}
static inline int MPI_Irecv(void*, int, MPI_Datatype, int, int, MPI_Comm, MPI_Request*) { return 0; }
static inline int MPI_Isend(const void*, int, MPI_Datatype, int, int, MPI_Comm, MPI_Request*) { return 0; }
static inline int MPI_Waitall(int, MPI_Request*, MPI_Status*) { return 0; }
static inline int MPI_Send(const void*, int, MPI_Datatype, int, int, MPI_Comm) { return 0; }
static inline int MPI_Recv(void*, int, MPI_Datatype, int, int, MPI_Comm, MPI_Status*) { return 0; }

static inline int MPI_Allreduce(const void* in, void* out, int count, MPI_Datatype t, MPI_Op, MPI_Comm) {
    std::memcpy(out, in, (size_t)count * mpi__tsize(t)); return 0;   // 1 proc: identidade
}
static inline int MPI_Reduce(const void* in, void* out, int count, MPI_Datatype t, MPI_Op, int, MPI_Comm) {
    std::memcpy(out, in, (size_t)count * mpi__tsize(t)); return 0;
}

// Tipos derivados: com 1 processo nunca ha envio real, entao basta existir.
static inline int MPI_Type_create_struct(int, const int*, const MPI_Aint*, const MPI_Datatype*, MPI_Datatype* t) { *t = 0; return 0; }
static inline int MPI_Type_create_resized(MPI_Datatype, MPI_Aint, MPI_Aint, MPI_Datatype* t) { *t = 0; return 0; }
static inline int MPI_Type_create_subarray(int, const int*, const int*, const int*, int, MPI_Datatype, MPI_Datatype* t) { *t = 0; return 0; }
static inline int MPI_Type_commit(MPI_Datatype*) { return 0; }
static inline int MPI_Type_free(MPI_Datatype*) { return 0; }
static inline int MPI_Bcast(void*, int, MPI_Datatype, int, MPI_Comm) { return 0; }
static inline int MPI_Gather(const void* in, int count, MPI_Datatype t, void* out, int, MPI_Datatype, int, MPI_Comm) {
    std::memcpy(out, in, (size_t)count * mpi__tsize(t)); return 0;
}
static inline int MPI_Get_processor_name(char* name, int* len) {
    std::strcpy(name, "localhost"); *len = 9; return 0;
}
