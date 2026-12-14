/* ----------------------------------------------------------------------
   SPARTA - Stochastic PArallel Rarefied-gas Time-accurate Analyzer
   http://sparta.github.io
   Steve Plimpton, sjplimp@gmail.com, Michael Gallis, magalli@sandia.gov
   Sandia National Laboratories

   Copyright (2014) Sandia Corporation.  Under the terms of Contract
   DE-AC04-94AL85000 with Sandia Corporation, the U.S. Government retains
   certain rights in this software.  This software is distributed under
   the GNU General Public License.

   See the README file in the top-level SPARTA directory.
------------------------------------------------------------------------- */

#include "spatype.h"
#include "mpi.h"
#include "stdlib.h"
#include "string.h"
#include "irregular_kokkos.h"
#include "particle.h"
#include "domain.h"
#include "comm.h"
#include "memory_kokkos.h"
#include "error.h"
#include "kokkos.h"



// DEBUG
#include "update.h"
#include "grid.h"

using namespace SPARTA_NS;

// allocate space for static class variable
// prototype for non-class function

//int *IrregularKokkos::proc_recv_copy;
int compare_standalone(const void *, const void *);

#define BUFFACTOR 1.5
#define BUFMIN 1000
#define BUFEXTRA 1000

// MPI tags for comm/batch yes
// distinct from tags 0 and 1, the only tags any MPI_ANY_SOURCE receive in
//   SPARTA uses, and every batched receive names its source, so a message
//   that arrives early can only be matched by the receive meant for it:
//   MPI keeps messages between one pair of procs with the same tag in order
// this is what lets augment_data_uniform_batch() drop the MPI_Barrier

enum{TAG_BATCH_COUNT=2,TAG_BATCH_DATA=3};

/* ---------------------------------------------------------------------- */

IrregularKokkos::IrregularKokkos(SPARTA *sparta) : Irregular(sparta)
{
  request_send = new MPI_Request[nprocs];
  batch_sendptr = NULL;
}

/* ---------------------------------------------------------------------- */

IrregularKokkos::~IrregularKokkos()
{
  if (copymode) return;

  delete [] request_send;

  memoryKK->destroy_kokkos(k_index_send,index_send);
  index_send = NULL;

  memoryKK->destroy_kokkos(k_index_self,index_self);
  index_self = NULL;
}

/* ----------------------------------------------------------------------
   create communication plan based on list of datums of uniform size
   n = # of datums to send
   proclist = proc to send each datum to, can include self
   sort = flag for sorting order of received datums by proc ID
   return total # of datums I will recv, including any to self
------------------------------------------------------------------------- */

int IrregularKokkos::create_data_uniform(int n, int *proclist, int sort)
{
  int i,m;

  // setup for collective comm
  // work1 = # of datums I send to each proc, set self to 0
  // work2 = 1 for all procs, used for ReduceScatter

  for (i = 0; i < nprocs; i++) {
    work1[i] = 0;
    work2[i] = 1;
  }
  for (i = 0; i < n; i++) work1[proclist[i]] = 1;
  work1[me] = 0;

  // nrecv = # of procs I receive messages from, not including self
  // options for performing ReduceScatter operation
  // some are more efficient on some machines at big sizes

#ifdef SPARTA_RS_ALLREDUCE_INPLACE
  MPI_Allreduce(MPI_IN_PLACE,work1,nprocs,MPI_INT,MPI_SUM,world);
  nrecv = work1[me];
#else
#ifdef SPARTA_RS_ALLREDUCE
  MPI_Allreduce(work1,work2,nprocs,MPI_INT,MPI_SUM,world);
  nrecv = work2[me];
#else
  MPI_Reduce_scatter(work1,&nrecv,work2,MPI_INT,MPI_SUM,world);
#endif
#endif

  // work1 = # of datums I send to each proc, including self
  // nsend = # of procs I send messages to, not including self

  for (i = 0; i < nprocs; i++) work1[i] = 0;
  for (i = 0; i < n; i++) work1[proclist[i]]++;

  nsend = 0;
  for (i = 0; i < nprocs; i++)
    if (work1[i]) nsend++;
  if (work1[me]) nsend--;

  // reallocate send and self index lists if necessary
  // could use n-work1[me] for length of index_send to be more precise

  if (n > indexmax) {
    indexmax = n;
    memoryKK->destroy_kokkos(k_index_send,index_send);
    memoryKK->create_kokkos(k_index_send,index_send,indexmax,"irregular:index_send");
    d_index_send = k_index_send.view_device();
  }

  if (work1[me] > indexselfmax) {
    indexselfmax = work1[me];
    memoryKK->destroy_kokkos(k_index_self,index_self);
    memoryKK->create_kokkos(k_index_self,index_self,indexselfmax,"irregular:index_self");
    d_index_self = k_index_self.view_device();
  }

  // proc_send = procs I send to
  // num_send = # of datums I send to each proc
  // num_self = # of datums I copy to self
  // to balance pattern of send messages:
  //   each proc starts with iproc > me, continues until iproc = me
  // reset work1 to store which send message each proc corresponds to

  int iproc = me;
  int isend = 0;
  for (i = 0; i < nprocs; i++) {
    iproc++;
    if (iproc == nprocs) iproc = 0;
    if (iproc == me) {
      num_self = work1[iproc];
      work1[iproc] = 0;
    } else if (work1[iproc]) {
      proc_send[isend] = iproc;
      num_send[isend] = work1[iproc];
      work1[iproc] = isend;
      isend++;
    }
  }

  // work2 = offsets into index_send for each proc I send to
  // m = ptr into index_self
  // index_send = list of which datums to send to each proc
  //   1st N1 values are datum indices for 1st proc,
  //   next N2 values are datum indices for 2nd proc, etc
  // index_self = list of which datums to copy to self

  work2[0] = 0;
  for (i = 1; i < nsend; i++) work2[i] = work2[i-1] + num_send[i-1];

  m = 0;
  for (i = 0; i < n; i++) {
    iproc = proclist[i];
    if (iproc == me) index_self[m++] = i;
    else {
      isend = work1[iproc];
      index_send[work2[isend]++] = i;
    }
  }
  k_index_self.modify_host();
  k_index_send.modify_host();

  // tell receivers how many datums I send them
  // sendmax = largest # of datums I send in a single message

  sendmax = 0;
  for (i = 0; i < nsend; i++) {
    MPI_Send(&num_send[i],1,MPI_INT,proc_send[i],0,world);
    sendmax = MAX(sendmax,num_send[i]);
  }

  // receive incoming messages
  // proc_recv = procs I recv from
  // num_recv = # of datums each proc sends me
  // nrecvdatum = total # of datums I recv

  nrecvdatum = 0;
  for (i = 0; i < nrecv; i++) {
    MPI_Recv(&num_recv[i],1,MPI_INT,MPI_ANY_SOURCE,0,world,status);
    proc_recv[i] = status->MPI_SOURCE;
    nrecvdatum += num_recv[i];
  }
  nrecvdatum += num_self;

  // sort proc_recv and num_recv by proc ID if requested
  // useful for debugging to insure reproducible ordering of received datums

  if (sort) {
    int *order = new int[nrecv];
    int *proc_recv_ordered = new int[nrecv];
    int *num_recv_ordered = new int[nrecv];

    for (i = 0; i < nrecv; i++) order[i] = i;
    proc_recv_copy = proc_recv;
    qsort(order,nrecv,sizeof(int),compare_standalone);

    int j;
    for (i = 0; i < nrecv; i++) {
      j = order[i];
      proc_recv_ordered[i] = proc_recv[j];
      num_recv_ordered[i] = num_recv[j];
    }

    memcpy(proc_recv,proc_recv_ordered,nrecv*sizeof(int));
    memcpy(num_recv,num_recv_ordered,nrecv*sizeof(int));
    delete [] order;
    delete [] proc_recv_ordered;
    delete [] num_recv_ordered;
  }

  // proc2recv[I] = which recv the Ith proc ID is
  // will only be accessed by procs I actually receive from

  for (i = 0; i < nrecv; i++) proc2recv[proc_recv[i]] = i;

  // barrier to insure all MPI_ANY_SOURCE messages are received
  // else another proc could proceed to exchange_data() and send to me

  MPI_Barrier(world);

  // return # of datums I will receive

  return nrecvdatum;
}

/* ----------------------------------------------------------------------
   augment communication plan with new datums of uniform size
   called after create_procs() created initial plan
   n = # of datums to send
   proclist = proc to send each datum to, can include self
   return total # of datums I will recv
------------------------------------------------------------------------- */

int IrregularKokkos::augment_data_uniform(int n, int *proclist)
{
  int i,m,iproc;

  augment_plan_uniform(n,proclist);

  // tell receivers how many datums I send them
  // sendmax = largest # of datums I send in a single message

  sendmax = 0;
  for (i = 0; i < nsend; i++) {
    MPI_Send(&num_send[i],1,MPI_INT,proc_send[i],0,world);
    sendmax = MAX(sendmax,num_send[i]);
  }

  // receive incoming messages
  // num_recv = # of datums each proc sends me
  // nrecvdatum = total # of datums I recv

  nrecvdatum = 0;
  for (i = 0; i < nrecv; i++) {
    MPI_Recv(&m,1,MPI_INT,MPI_ANY_SOURCE,0,world,status);
    iproc = status->MPI_SOURCE;
    num_recv[proc2recv[iproc]] = m;
    nrecvdatum += m;
  }
  nrecvdatum += num_self;

  // barrier to insure all MPI_ANY_SOURCE messages are received
  // else another proc could proceed to exchange_data() and send to me

  MPI_Barrier(world);

  // return # of datums I will receive

  return nrecvdatum;
}

/* ----------------------------------------------------------------------
   tally datums per message and build index_send and index_self for
     augment_data_uniform() and augment_data_uniform_batch()
   uses the procs of the plan created by create_procs()
------------------------------------------------------------------------- */

void IrregularKokkos::augment_plan_uniform(int n, int *proclist)
{
  int i,m,iproc,isend;

  // tally count of messages to each proc in num_send and num_self

  num_self = 0;
  for (i = 0; i < nsend; i++) work2[proc_send[i]] = 0;
  work2[me] = 0;
  for (i = 0; i < n; i++) work2[proclist[i]]++;
  for (i = 0; i < nsend; i++) num_send[i] = work2[proc_send[i]];
  num_self = work2[me];

  // reallocate send and self index lists if necessary
  // could use n-num_self for length of index_send to be more precise

  if (n > indexmax) {
    indexmax = n;
    memoryKK->destroy_kokkos(k_index_send,index_send);
    memoryKK->create_kokkos(k_index_send,index_send,indexmax,"irregular:index_send");
    d_index_send = k_index_send.view_device();
  }

  if (num_self > indexselfmax) {
    indexselfmax = num_self;
    memoryKK->destroy_kokkos(k_index_self,index_self);
    memoryKK->create_kokkos(k_index_self,index_self,indexselfmax,"irregular:index_self");
    d_index_self = k_index_self.view_device();
  }

  // work2 = offsets into index_send for each proc I send to
  // m = ptr into index_self
  // index_send = list of which datums to send to each proc
  //   1st N1 values are datum indices for 1st proc,
  //   next N2 values are datum indices for 2nd proc, etc
  // index_self = list of which datums to copy to self

  work2[0] = 0;
  for (i = 1; i < nsend; i++) work2[i] = work2[i-1] + num_send[i-1];

  if (num_self) {
    m = 0;
    for (i = 0; i < n; i++) {
      iproc = proclist[i];
      if (iproc == me) index_self[m++] = i;
      else {
        isend = work1[iproc];
        index_send[work2[isend]++] = i;
      }
    }
    k_index_self.modify_host();
    k_index_send.modify_host();
  } else {
    for (i = 0; i < n; i++) {
      isend = work1[proclist[i]];
      index_send[work2[isend]++] = i;
    }
    k_index_send.modify_host();
  }
}

/* ----------------------------------------------------------------------
   same as augment_data_uniform(), for package kokkos comm/batch yes
   counts are exchanged only with the known neighbors of the plan,
     using non-blocking calls and a dedicated tag, with no MPI_ANY_SOURCE
     and so no MPI_Barrier, see TAG_BATCH_COUNT
   must be paired with IrregularKokkos::exchange_uniform() with comm/batch
     yes, which also uses dedicated tags; other callers (comm serial,
     Comm::irregular_uniform_neighs()) pair the plan with
     Irregular::exchange_uniform(), which uses tag 0 and needs the barrier,
     so they keep using augment_data_uniform()
   return total # of datums I will recv
------------------------------------------------------------------------- */

int IrregularKokkos::augment_data_uniform_batch(int n, int *proclist)
{
  int i;

  augment_plan_uniform(n,proclist);

  // num_recv[i] = # of datums proc_recv[i] sends me

  for (i = 0; i < nrecv; i++)
    MPI_Irecv(&num_recv[i],1,MPI_INT,proc_recv[i],TAG_BATCH_COUNT,
              world,&request[i]);

  // sendmax = largest # of datums I send in a single message

  sendmax = 0;
  for (i = 0; i < nsend; i++) {
    MPI_Isend(&num_send[i],1,MPI_INT,proc_send[i],TAG_BATCH_COUNT,
              world,&request_send[i]);
    sendmax = MAX(sendmax,num_send[i]);
  }

  // status (nprocs entries), not MPI_STATUSES_IGNORE, which the MPI STUBS
  //   do not define

  if (nrecv) MPI_Waitall(nrecv,request,status);
  if (nsend) MPI_Waitall(nsend,request_send,status);

  nrecvdatum = num_self;
  for (i = 0; i < nrecv; i++) nrecvdatum += num_recv[i];
  return nrecvdatum;
}

/* ----------------------------------------------------------------------
   communicate uniform-size datums via existing plan
   sendbuf = list of datums to send
   nbytes = size of each datum
   recvbuf = received datums, including copied from me
------------------------------------------------------------------------- */

void IrregularKokkos::exchange_uniform(DAT::t_char_1d d_sendbuf_in, int nbytes_in,
                                       char* d_recvbuf_ptr, DAT::t_char_1d d_recvbuf_in)
{
  nbytes = nbytes_in;
  d_sendbuf = d_sendbuf_in;
  d_recvbuf = d_recvbuf_in;

  const int gpu_aware_flag = sparta->kokkos->gpu_aware_flag;
  const int batch_flag = sparta->kokkos->comm_batch_flag;
  const int tag = batch_flag ? TAG_BATCH_DATA : 0;

  // received datums occupy bytes [selfbytes,recvbytes) of recvbuf,
  //   self datums occupy [0,selfbytes)

  const bigint selfbytes = (bigint)num_self*nbytes;
  const bigint recvbytes = (bigint)nrecvdatum*nbytes;

  // datum_type = MPI datatype for one datum of nbytes
  // all message sizes become datum counts < 2^31,
  //   so the int count arg of MPI calls cannot overflow
  //   even when a message byte count exceeds 2 GB

  // cached across calls: this runs every timestep from migrate_particles

  MPI_Datatype datum_type = uniform_datum_type(nbytes);

  // MPI is not ordered with the Kokkos execution space, so device work that
  //   still touches the receive buffer must finish before receives are posted
  // GPU-aware: receives land in device memory, e.g. the tail of the particle
  //   array, which ParticleKokkos::compress_migrate() may still be reading
  // not GPU-aware: receives land in h_recvbuf, which the previous call's
  //   asynchronous host -> device copy may still be reading
  // batched path: pack all messages first, so the one fence after the pack
  //   also covers this, then post receives and send
  // per-message path: fence here
  // either way GPU-aware or not has the same fences, the only extra work
  //   when not GPU-aware is the host <--> device copies themselves

  if (batch_flag) pack_batch();
  else DeviceType().fence();

  // not GPU-aware: receive into a pinned host buffer, grown only as needed
  // after the fence, so no pending copy reads the buffer being replaced

  if (!gpu_aware_flag && recvbytes > (bigint)h_recvbuf.extent(0))
    h_recvbuf = t_char_1d_pinned(Kokkos::view_alloc("irregular:recvbuf:host",
                                                    Kokkos::WithoutInitializing),
                                 (bigint)(BUFFACTOR*recvbytes));

  // post all receives, starting after self copies

  char *recvptr = gpu_aware_flag ? d_recvbuf_ptr : h_recvbuf.data();
  bigint offset = selfbytes;
  for (int irecv = 0; irecv < nrecv; irecv++) {
    MPI_Irecv(recvptr+offset,num_recv[irecv],datum_type,
              proc_recv[irecv],tag,world,&request[irecv]);
    offset += (bigint)num_recv[irecv]*nbytes;
  }

  if (batch_flag) {

    // all messages are already packed, post them all at once

    bigint offset_bytes = 0;
    for (int isend = 0; isend < nsend; isend++) {
      MPI_Isend(batch_sendptr+offset_bytes,num_send[isend],datum_type,
                proc_send[isend],tag,world,&request_send[isend]);
      offset_bytes += (bigint)num_send[isend]*nbytes;
    }

  } else {

    // grow buf to hold the largest send, never shrink it
    // bufmax is bigint since largest send message can exceed 2 GB

    const bigint sendbytes = (bigint)sendmax*nbytes;
    if (sendbytes > bufmax) bufmax = sendbytes;
    if ((bigint)d_buf.extent(0) < bufmax)
      d_buf = DAT::t_char_1d(Kokkos::view_alloc("irregular:buf",
                                                Kokkos::WithoutInitializing),bufmax);
    if (!gpu_aware_flag && (bigint)h_buf.extent(0) < bufmax)
      h_buf = t_char_1d_pinned(Kokkos::view_alloc("irregular:buf:host",
                                                  Kokkos::WithoutInitializing),bufmax);

    // send each message
    // pack buf with list of datums
    // m = index of datum in sendbuf

    k_index_send.sync_device();

    offset_send = 0;
    for (int isend = 0; isend < nsend; isend++) {
      const int count = num_send[isend];

      copymode = 1;
      Kokkos::parallel_for(Kokkos::RangePolicy<DeviceType, TagIrregularPackBuffer>(0,count),*this);
      copymode = 0;

      // not GPU-aware: queue the copy of just this message to the host
      //   behind the pack kernel
      // one fence either way, then MPI reads d_buf or h_buf

      if (!gpu_aware_flag) {
        const std::pair<size_t,size_t> range(0,(size_t)count*nbytes);
        Kokkos::deep_copy(DeviceType(),Kokkos::subview(h_buf,range),
                          Kokkos::subview(d_buf,range));
      }
      DeviceType().fence();

      char *sendptr = gpu_aware_flag ? d_buf.data() : h_buf.data();
      MPI_Send(sendptr,count,datum_type,proc_send[isend],tag,world);
      offset_send += count;
    }
  }

  // copy datums to self, on the device, into the start of recvbuf
  // done on the device for GPU-aware or not: the self datums never need
  //   to visit the host
  // no fence: receives write a disjoint part of recvbuf, later kernels are
  //   ordered after it, and host access goes through deep_copy() or a
  //   DualView sync, which fence

  if (num_self) {
    k_index_self.sync_device();
    copymode = 1;
    Kokkos::parallel_for(Kokkos::RangePolicy<DeviceType, TagIrregularUnpackBufferSelf>(0,num_self),*this);
    copymode = 0;
  }

  // wait on all incoming messages

  if (nrecv)
    MPI_Waitall(nrecv,request,status);

  // batched sends must complete before d_batchbuf or h_batchbuf is reused

  if (batch_flag && nsend)
    MPI_Waitall(nsend,request_send,status);

  // not GPU-aware: queue the copy of only the received bytes to the device
  // no fence: later kernels are ordered after it, host access goes through
  //   a fencing sync, and the next call fences before reusing h_recvbuf

  if (!gpu_aware_flag && recvbytes > selfbytes) {
    const std::pair<size_t,size_t> range((size_t)selfbytes,(size_t)recvbytes);
    Kokkos::deep_copy(DeviceType(),Kokkos::subview(d_recvbuf,range),
                      Kokkos::subview(h_recvbuf,range));
  }
}

KOKKOS_INLINE_FUNCTION
void IrregularKokkos::operator()(TagIrregularPackBuffer, const int &i) const {
  const int m = d_index_send[offset_send + i];
  memcpy(&d_buf[(bigint)i*nbytes],&d_sendbuf[(bigint)m*nbytes],nbytes);
}

KOKKOS_INLINE_FUNCTION
void IrregularKokkos::operator()(TagIrregularPackBufferBatch, const int &i) const {
  const int m = d_index_send[i];
  memcpy(&d_batchbuf[(bigint)i*nbytes],&d_sendbuf[(bigint)m*nbytes],nbytes);
}

/* ----------------------------------------------------------------------
   pack every outgoing message for exchange_uniform() at once,
     enabled by package kokkos comm/batch yes
   index_send already lists the datums for message 0, then message 1, ...
     so a single kernel over all of them packs every message into its own
     contiguous slice of d_batchbuf, the same layout the per-message loop
     produces one message at a time
   one fence covers the whole pack and, when not GPU-aware, its host copy,
     then exchange_uniform() posts all messages with MPI_Isend so their
     latencies overlap instead of adding up
   sets batch_sendptr to the buffer MPI sends from
------------------------------------------------------------------------- */

void IrregularKokkos::pack_batch()
{
  const int gpu_aware_flag = sparta->kokkos->gpu_aware_flag;

  // nsenddatum = total # of datums sent, fits in int since
  //   create_data_uniform() and augment_data_uniform() take an int count

  int nsenddatum = 0;
  for (int isend = 0; isend < nsend; isend++) nsenddatum += num_send[isend];
  const bigint sendbytes = (bigint)nsenddatum*nbytes;

  // grow buffers with headroom so they are not reallocated every step

  if (sendbytes > (bigint)d_batchbuf.extent(0)) {
    const bigint newbytes = (bigint)(BUFFACTOR*sendbytes);
    d_batchbuf = DAT::t_char_1d(Kokkos::view_alloc("irregular:batchbuf",
                                                   Kokkos::WithoutInitializing),newbytes);
  }
  if (!gpu_aware_flag && h_batchbuf.extent(0) < d_batchbuf.extent(0))
    h_batchbuf = t_char_1d_pinned(Kokkos::view_alloc("irregular:batchbuf:host",
                                                   Kokkos::WithoutInitializing),
                                d_batchbuf.extent(0));

  if (nsenddatum) {
    k_index_send.sync_device();
    copymode = 1;
    Kokkos::parallel_for(Kokkos::RangePolicy<DeviceType, TagIrregularPackBufferBatch>(0,nsenddatum),*this);
    copymode = 0;
  }

  // not GPU-aware: queue the copy of the packed bytes to the host
  // then always fence, even with nothing to send, since exchange_uniform()
  //   relies on it before posting receives

  if (!gpu_aware_flag && nsenddatum) {
    const std::pair<size_t,size_t> range(0,(size_t)sendbytes);
    Kokkos::deep_copy(DeviceType(),Kokkos::subview(h_batchbuf,range),
                      Kokkos::subview(d_batchbuf,range));
  }
  DeviceType().fence();

  batch_sendptr = gpu_aware_flag ? d_batchbuf.data() : h_batchbuf.data();
}

/* ---------------------------------------------------------------------- */

KOKKOS_INLINE_FUNCTION
void IrregularKokkos::operator()(TagIrregularUnpackBufferSelf, const int &i) const {
  const int m = d_index_self[i];
  memcpy(&d_recvbuf[(bigint)i*nbytes],&d_sendbuf[(bigint)m*nbytes],nbytes);
}
