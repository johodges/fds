!> \brief Routines for handling vtk output

MODULE VTK_FDS_INTERFACE

USE PRECISION_PARAMETERS
USE MESH_VARIABLES
USE GLOBAL_CONSTANTS
USE MESH_POINTERS
USE OUTPUT_DATA
USE OUTPUT_CLOCKS
USE DEVICE_VARIABLES
USE PROPERTY_DATA
USE DUMP, ONLY : DUMP_MESH_SPREADSHEET_OUTPUTS,GAS_PHASE_OUTPUT,SOLID_PHASE_OUTPUT,PARTICLE_OUTPUT,&
                 GET_SMOKE3D_QQ,GET_GEOMSIZES,GET_GEOMINFO,GET_GEOMVALS,GETSLICEDIR,&
                 COMPUTE_PARTICLE_FLUXES,GET_SLICE_QUANTITY,GET_SLICE_CORNER_WEIGHTS,DRY
#ifdef WITH_HDF5
USE HDF5
#endif
USE MPI_F08
USE COMPLEX_GEOMETRY, ONLY : WRITE_GEOM,WRITE_GEOM_ALL,CC_FGSC,CC_IDCF,CC_IDCC,CC_UNKZ,CC_FTYPE_RCGAS,&
                             CC_FTYPE_CFGAS,CC_FTYPE_CFINB,CC_SOLID,CC_CGSC,CC_CUTCFE,TRIANGULATE,&
                             CC_VGSC,CC_GASPHASE,MAKE_UNIQUE_VERT_ARRAY,AVERAGE_FACE_VALUES

IMPLICIT NONE (TYPE,EXTERNAL)
PRIVATE

! Pointers used by the VTKHDF output drivers below (mirrors the set carried by DUMP)

TYPE (LAGRANGIAN_PARTICLE_TYPE), POINTER :: LP
TYPE (LAGRANGIAN_PARTICLE_CLASS_TYPE), POINTER :: LPC
TYPE (PROPERTY_TYPE), POINTER :: PY
TYPE (SLICE_TYPE), POINTER :: SL
TYPE (BOUNDARY_FILE_TYPE), POINTER :: BF

! HDF5 identifiers and per-mesh sizing for the VTKHDF output files

#ifdef WITH_HDF5
! Total number of obst and geom patches in each mesh
! 2*NMESHES arrays. odds include OBST patches, evens include GEOM patches
INTEGER(IB32), ALLOCATABLE, DIMENSION(:) :: NCELLS_VTK, NPOINTS_VTK, NCONNECTIONS_VTK

!> \brief Grid of one part of a VTKHDF UnstructuredGrid, as built for one mesh

TYPE VTK_PART_TYPE
   INTEGER :: NP=0                                       !< Number of points
   INTEGER :: NC=0                                       !< Number of cells
   INTEGER :: NK=0                                       !< Number of connectivity ids
   REAL(FB), ALLOCATABLE, DIMENSION(:,:) :: VERTICES     !< Point coordinates, 3 by NP
   REAL(FB), ALLOCATABLE, DIMENSION(:,:) :: COLORS       !< Cell colours, 3 by NC, where the file has them
   INTEGER(IB32), ALLOCATABLE, DIMENSION(:) :: CONNECT   !< Points of each cell, numbered from 0 within the part
   INTEGER(IB32), ALLOCATABLE, DIMENSION(:) :: OFFSETS   !< Start of each cell in CONNECT, NC+1 values from 0
   INTEGER(IB8), ALLOCATABLE, DIMENSION(:) :: TYPES      !< VTK cell type of each cell
END TYPE VTK_PART_TYPE

INTEGER(HID_T) :: HDF_SM3D_FILE_ID, HDF_SM3D_PLIST_ID, HDF_SM3D_CRP_LIST
INTEGER(HID_T) :: HDF_SM3D_G1,HDF_SM3D_G2,HDF_SM3D_G3,HDF_SM3D_G4,HDF_SM3D_G5,HDF_SM3D_G6,HDF_SM3D_G7 ! Group identifier
INTEGER(HID_T) :: HDF_SM3D_COUNTER=0
INTEGER, ALLOCATABLE, DIMENSION(:) :: HDF_SM3D_NPOINTS   ! Number of Smoke3D points of each mesh

LOGICAL :: SLCF_UNFLUSHED=.FALSE.,SM3D_UNFLUSHED=.FALSE.,BNDF_UNFLUSHED=.FALSE.,PART_UNFLUSHED=.FALSE. ! Written since last flush

INTEGER(HID_T), ALLOCATABLE, DIMENSION(:) :: HDF_SLCF_FILE_ID, HDF_SLCF_PLIST_ID, HDF_SLCF_CRP_LIST
INTEGER(HID_T), ALLOCATABLE, DIMENSION(:) :: HDF_SLCF_G1,HDF_SLCF_G2,HDF_SLCF_G3,HDF_SLCF_G4
INTEGER(HID_T), ALLOCATABLE, DIMENSION(:) :: HDF_SLCF_G5,HDF_SLCF_G6,HDF_SLCF_G7 ! Group identifier
INTEGER(HID_T), ALLOCATABLE, DIMENSION(:) :: HDF_SLCF_COUNTER
! Per-mesh point and cell counts for each unique slice plane
INTEGER(IB32), ALLOCATABLE, DIMENSION(:,:) :: HDF_SLCF_G1_NCELLS, HDF_SLCF_G1_NPOINTS
! Each unique slice plane's file is opened only by the processes with points on the plane.  The
! file's communicator holds them, and its first process leads, writing the values they share.
TYPE(MPI_COMM), ALLOCATABLE, DIMENSION(:) :: HDF_SLCF_COMM
LOGICAL, ALLOCATABLE, DIMENSION(:) :: HDF_SLCF_IN, HDF_SLCF_LEAD
! Unique slice plane of each requested slice, and the slice's index on each mesh of this process
INTEGER, ALLOCATABLE, DIMENSION(:) :: VTK_SLICE_PLANE
INTEGER, ALLOCATABLE, DIMENSION(:,:) :: VTK_SLICE_INDEX

INTEGER(HID_T) :: HDF_BNDF_FILE_ID, HDF_BNDF_PLIST_ID, HDF_BNDF_CRP_LIST
INTEGER(HID_T) :: HDF_BNDF_G1,HDF_BNDF_G2,HDF_BNDF_G3,HDF_BNDF_G4,HDF_BNDF_G5,HDF_BNDF_G6,HDF_BNDF_G7 ! Group identifier
INTEGER(HID_T) :: HDF_BNDF_COUNTER=0

INTEGER(HID_T), ALLOCATABLE, DIMENSION(:) :: HDF_PART_FILE_ID, HDF_PART_PLIST_ID, HDF_PART_CRP_LIST
INTEGER(HID_T), ALLOCATABLE, DIMENSION(:) :: HDF_PART_G1,HDF_PART_G2,HDF_PART_G3,HDF_PART_G4
INTEGER(HID_T), ALLOCATABLE, DIMENSION(:) :: HDF_PART_G5,HDF_PART_G6,HDF_PART_G7
INTEGER(HID_T), ALLOCATABLE, DIMENSION(:) :: HDF_PART_COUNTER

! One collective data-transfer property list is shared by every VTKHDF write.  It is
! created on first use and lives for the run.

INTEGER(HID_T) :: VTK_DXPL_ID=-1_HID_T


! Chunk sizes (in elements).  Every chunk costs a B-tree entry and a filter pipeline pass,
! so the datasets that grow by one value per output time use chunks of VTK_CHUNK_MIN, and
! no chunk is longer than VTK_CHUNK_MAX, so that one fits in the chunk cache.

INTEGER(HSIZE_T), PARAMETER :: VTK_CHUNK_MIN=1024_HSIZE_T, VTK_CHUNK_MAX=1048576_HSIZE_T

! Chunk length (in points) for the particle arrays.  Their length changes at every output
! time, and a class usually has no particles at all when its file is created, so the chunk
! is fixed rather than taken from the first output time.

INTEGER, PARAMETER :: VTK_PART_CHUNK=4096

! Metadata block size (bytes) for the VTKHDF files.  HDF5 allocates metadata in blocks
! of this size, and whatever is left over at the end of the last block stays in the file
! as slack, so an oversized value costs every file a fixed lump of dead space: at 1 MB
! the files of the Verification/VTK cases hold more slack than data.

INTEGER(HSIZE_T), PARAMETER :: VTK_META_BLOCK_SIZE=65536_HSIZE_T

! Open dataset handles, keyed by the group they live in and their name.  Reaching a dataset
! by name costs an H5Lexists and an H5Dopen, both collective because the file access
! property list asks for collective metadata operations, and closing it evicts its chunks
! from the chunk cache, which costs a filter pipeline round trip at the next append.  The
! handles are held open for the life of the file instead.  VTK_DSET_CACHE_PURGE closes them.

INTEGER, PARAMETER :: VTK_DSET_CACHE_MAX=2048
INTEGER, PARAMETER :: VTK_DSET_NAME_LEN=64
INTEGER(HID_T) :: VTK_DSET_CACHE_GROUP(VTK_DSET_CACHE_MAX)=-1_HID_T
INTEGER(HID_T) :: VTK_DSET_CACHE_ID(VTK_DSET_CACHE_MAX)=-1_HID_T
CHARACTER(VTK_DSET_NAME_LEN) :: VTK_DSET_CACHE_NAME(VTK_DSET_CACHE_MAX)=''
INTEGER :: VTK_DSET_CACHE_N=0

#endif

PUBLIC WRITE_PARAVIEW_STATE_FILE,EXCHANGE_NSLICE_INFO
#ifdef WITH_HDF5
! Everything the rest of FDS needs from the VTKHDF writers.  The HDF5 plumbing is private.

PUBLIC WRITE_VTKHDF_GEOM_FILE,DUMP_VTK_MESH_OUTPUTS_SERIES,FLUSH_VTKHDF,&
       CLOSE_VTKHDF_BNDF,CLOSE_VTKHDF_SMOKE3D,CLOSE_VTKHDF_SLICE,CLOSE_VTKHDF_PART
#endif

CONTAINS


#ifdef WITH_HDF5

!> \brief Build the VTK hexahedral cells spanning an entire mesh
!>
!> \param NM Mesh number
!> \param NC Number of cells (out)
!> \param NP Number of points (out)
!> \param VERTICES Point coordinates, allocated here (out)
!> \param CONNECT Point indices of each cell, allocated here (out)
!> \param OFFSETS Where each cell starts in CONNECT, allocated here (out)
!> \param VTKC_TYPE VTK cell type of each cell, allocated here (out)
!>
!> Connectivity is local to the mesh, as it is for every VTKHDF output, so the
!> mesh becomes one partition of the assembled grid.

SUBROUTINE BUILD_VTK_GAS_PHASE_GEOMETRY2(NM, &
                                        NC, NP, VERTICES, CONNECT, OFFSETS, VTKC_TYPE)

INTEGER :: NX, NY, NZ, NC, NP, I, J, K, IFACT, JFACT, KFACT
REAL(FB), ALLOCATABLE, DIMENSION(:,:) :: VERTICES
INTEGER(IB32), ALLOCATABLE, DIMENSION(:) :: CONNECT, OFFSETS
INTEGER(IB8), ALLOCATABLE, DIMENSION(:) :: VTKC_TYPE
INTEGER, INTENT(IN) :: NM

NX = SIZE(MESHES(NM)%X)
NY = SIZE(MESHES(NM)%Y)
NZ = SIZE(MESHES(NM)%Z)

NP = NX*NY*NZ
NC = (NX-1)*(NY-1)*(NZ-1)

! Fill point data
ALLOCATE(VERTICES(3,NP))
IFACT = 1
DO K = 0, NZ-1
   DO J = 0, NY-1
      DO I = 0, NX-1
         VERTICES(1, IFACT)=REAL(MESHES(NM)%X(I),FB)
         VERTICES(2, IFACT)=REAL(MESHES(NM)%Y(J),FB)
         VERTICES(3,IFACT)=REAL(MESHES(NM)%Z(K),FB)
         IFACT = IFACT + 1
      ENDDO
   ENDDO
ENDDO

! Fill cell data
ALLOCATE(CONNECT(NC*8))
DO I = 1, NX-1
   IFACT = (I-1)
   DO J = 1, NY-1
      JFACT = (J-1)*(NX-1)
      DO K = 1, NZ-1
         KFACT = (K - 1)*(NY-1)*(NX-1)
         CONNECT((IFACT+JFACT+KFACT)*8+1) = (K-1)*(NY*NX) + (J-1)*NX + I-1
         CONNECT((IFACT+JFACT+KFACT)*8+2) = (K-1)*(NY*NX) + (J-1)*NX + I
         CONNECT((IFACT+JFACT+KFACT)*8+3) = (K-1)*(NY*NX) + (J)*NX + I-1
         CONNECT((IFACT+JFACT+KFACT)*8+4) = (K-1)*(NY*NX) + (J)*NX + I
         CONNECT((IFACT+JFACT+KFACT)*8+5) = (K)*(NY*NX) + (J-1)*NX + I-1
         CONNECT((IFACT+JFACT+KFACT)*8+6) = (K)*(NY*NX) + (J-1)*NX + I
         CONNECT((IFACT+JFACT+KFACT)*8+7) = (K)*(NY*NX) + (J)*NX + I-1
         CONNECT((IFACT+JFACT+KFACT)*8+8) = (K)*(NY*NX) + (J)*NX + I
      ENDDO
   ENDDO
ENDDO

ALLOCATE(OFFSETS(NC+1))
ALLOCATE(VTKC_TYPE(NC))

OFFSETS(1) = 0
DO I=1,NC
   OFFSETS(I+1) = (I)*8_IB32
   VTKC_TYPE(I) = 11_IB8
ENDDO

ENDSUBROUTINE BUILD_VTK_GAS_PHASE_GEOMETRY2


!> \brief Build the VTK cells covering one slice within one mesh
!>
!> \param NM Mesh number
!> \param SL Slice to build the geometry for
!> \param NTSL Terrain slice counter, used to index K_AGL_SLICE
!> \param NC Number of cells (out)
!> \param NP Number of points (out)
!> \param VERTICES Point coordinates, allocated here (out)
!> \param CONNECT Point indices of each cell, allocated here (out)
!> \param OFFSETS Where each cell starts in CONNECT, allocated here (out)
!> \param VTKC_TYPE VTK cell type of each cell, allocated here (out)
!>
!> A slice with a degenerate direction is a sheet of quadrilaterals; one with none
!> is a block of hexahedra.  A terrain slice follows the ground, so its points take
!> their height from K_AGL_SLICE rather than from the slice plane.

SUBROUTINE BUILD_VTK_SLICE_GEOMETRY2(NM, SL, NTSL, &
                                        NC, NP, VERTICES, CONNECT, OFFSETS, VTKC_TYPE)

INTEGER :: NX, NY, NZ, NC, NP, I, J, K, IFACT, JFACT, KFACT, KTS
INTEGER :: I1,I2,J1,J2,K1,K2,L1,L2,N1,N2
REAL(FB), ALLOCATABLE, DIMENSION(:,:) :: VERTICES
INTEGER(IB32), ALLOCATABLE, DIMENSION(:) :: CONNECT, OFFSETS
INTEGER(IB8), ALLOCATABLE, DIMENSION(:) :: VTKC_TYPE
INTEGER, INTENT(IN) :: NM, NTSL
TYPE(SLICE_TYPE), POINTER, INTENT(IN) :: SL

I1  = SL%I1
I2  = SL%I2
J1  = SL%J1
J2  = SL%J2
K1  = SL%K1
K2  = SL%K2

NX = I2 + 1 - I1
NY = J2 + 1 - J1
NZ = K2 + 1 - K1

NP = NX*NY*NZ
NC = MAX((NX-1),1)*MAX((NY-1),1)*MAX((NZ-1),1)

! Fill point data
ALLOCATE(VERTICES(3,NP))
IF (I2-I1==0 .OR. J2-J1==0 .OR. K2-K1==0) THEN
   IFACT = 1
   IF (I2-I1==0) THEN
      DO K = K1, K2
         DO J = J1, J2
            VERTICES(1,IFACT)=REAL(MESHES(NM)%X(I1),FB)
            VERTICES(2,IFACT)=REAL(MESHES(NM)%Y(J),FB)
            VERTICES(3,IFACT)=REAL(MESHES(NM)%Z(K),FB)
            IFACT = IFACT + 1
         ENDDO
      ENDDO
   ELSEIF (J2-J1==0) THEN
      DO K = K1, K2
         DO I = I1, I2
            VERTICES(1,IFACT)=REAL(MESHES(NM)%X(I),FB)
            VERTICES(2,IFACT)=REAL(MESHES(NM)%Y(J1),FB)
            VERTICES(3,IFACT)=REAL(MESHES(NM)%Z(K),FB)
            IFACT = IFACT + 1
         ENDDO
      ENDDO
   ELSEIF (K2-K1==0) THEN
      DO J = J1, J2
         DO I = I1, I2
            VERTICES(1,IFACT)=REAL(MESHES(NM)%X(I),FB)
            VERTICES(2,IFACT)=REAL(MESHES(NM)%Y(J),FB)
            IF (SL%TERRAIN_SLICE) THEN
               KTS = MESHES(NM)%K_AGL_SLICE(I,J,NTSL)
               VERTICES(3,IFACT)=REAL(MESHES(NM)%Z(KTS),FB)
            ELSE
               VERTICES(3,IFACT)=REAL(MESHES(NM)%Z(K1),FB)
            ENDIF
            IFACT = IFACT + 1
         ENDDO
      ENDDO
   ENDIF
ELSE
   IFACT = 1
   DO K = K1, K2
      DO J = J1, J2
         DO I = I1, I2
            VERTICES(1,IFACT)=REAL(MESHES(NM)%X(I),FB)
            VERTICES(2,IFACT)=REAL(MESHES(NM)%Y(J),FB)
            VERTICES(3,IFACT)=REAL(MESHES(NM)%Z(K),FB)
            IFACT = IFACT + 1
         ENDDO
      ENDDO
   ENDDO
ENDIF

! Fill cell data
ALLOCATE(OFFSETS(NC+1))
ALLOCATE(VTKC_TYPE(NC))
IF (I2-I1==0 .OR. J2-J1==0 .OR. K2-K1==0) THEN
   !2-D slice
   ALLOCATE(CONNECT(NC*4))

   IF (I2-I1==0) THEN
      L1=J1 ; L2=J2
      N1=K1 ; N2=K2;
   ELSEIF (J2-J1==0) THEN
      L1=I1 ; L2=I2
      N1=K1 ; N2=K2;
   ELSEIF (K2-K1==0) THEN
      L1=I1 ; L2=I2
      N1=J1 ; N2=J2;
   ENDIF

   IFACT = 0
   DO I = 1, (L2-L1)
      DO J = 1, (N2-N1)
         CONNECT((IFACT)*4+1) = (L2-L1+1)*(J-1)+(I-1)
         CONNECT((IFACT)*4+2) = (L2-L1+1)*(J-1)+(I)
         CONNECT((IFACT)*4+3) = (L2-L1+1)*(J)+(I-1)
         CONNECT((IFACT)*4+4) = (L2-L1+1)*(J)+(I)
         IFACT = IFACT+1
      ENDDO
   ENDDO
   OFFSETS(1) = 0
   DO I=1,NC
      OFFSETS(I+1) = (I)*4_IB32
      VTKC_TYPE(I) = 8_IB8
   ENDDO

ELSE
   !3-D slice
   ALLOCATE(CONNECT(NC*8))
   DO I = 1, NX-1
      IFACT = (I-1)
      DO J = 1, NY-1
         JFACT = (J-1)*(NX-1)
         DO K = 1, NZ-1
            KFACT = (K - 1)*(NY-1)*(NX-1)
            CONNECT((IFACT+JFACT+KFACT)*8+1) = (K-1)*(NY*NX) + (J-1)*NX + I-1
            CONNECT((IFACT+JFACT+KFACT)*8+2) = (K-1)*(NY*NX) + (J-1)*NX + I
            CONNECT((IFACT+JFACT+KFACT)*8+3) = (K-1)*(NY*NX) + (J)*NX + I-1
            CONNECT((IFACT+JFACT+KFACT)*8+4) = (K-1)*(NY*NX) + (J)*NX + I
            CONNECT((IFACT+JFACT+KFACT)*8+5) = (K)*(NY*NX) + (J-1)*NX + I-1
            CONNECT((IFACT+JFACT+KFACT)*8+6) = (K)*(NY*NX) + (J-1)*NX + I
            CONNECT((IFACT+JFACT+KFACT)*8+7) = (K)*(NY*NX) + (J)*NX + I-1
            CONNECT((IFACT+JFACT+KFACT)*8+8) = (K)*(NY*NX) + (J)*NX + I
         ENDDO
      ENDDO
   ENDDO

   OFFSETS(1) = 0
   DO I=1,NC
      OFFSETS(I+1) = (I)*8_IB32
      VTKC_TYPE(I) = 11_IB8
   ENDDO

ENDIF

ENDSUBROUTINE BUILD_VTK_SLICE_GEOMETRY2


!> \brief Build the VTK quadrilaterals covering one boundary patch
!>
!> \param NM Mesh number
!> \param PA Patch to build the geometry for
!> \param NCELLS Number of cells (out)
!> \param NPOINTS Number of points (out)
!> \param X_PTS Point x coordinates, allocated here (out)
!> \param Y_PTS Point y coordinates, allocated here (out)
!> \param Z_PTS Point z coordinates, allocated here (out)
!> \param CONNECT Point indices of each cell, allocated here (out)
!> \param OFFSETS Where each cell starts in CONNECT, allocated here (out)
!> \param VTKC_TYPE VTK cell type of each cell, allocated here (out)
!>
!> The patch lies in the plane normal to PA%IOR, so which pair of mesh directions
!> the quadrilaterals span depends on that orientation.

SUBROUTINE BUILD_VTK_SOLID_PHASE_GEOMETRY(NM, PA, &
                                          NCELLS, NPOINTS, X_PTS, Y_PTS, Z_PTS, CONNECT, OFFSETS, VTKC_TYPE)

INTEGER :: NX,NY,NZ,NCELLS,NPOINTS,I,J,K,IFACT,L1,L2,N1,N2
REAL(FB), ALLOCATABLE, DIMENSION(:) :: X_PTS, Y_PTS, Z_PTS
INTEGER(IB32), ALLOCATABLE, DIMENSION(:) :: CONNECT, OFFSETS
INTEGER(IB8), ALLOCATABLE, DIMENSION(:) :: VTKC_TYPE
INTEGER, INTENT(IN) :: NM
TYPE(PATCH_TYPE), POINTER, INTENT(IN) :: PA

! Fill point data
SELECT CASE(ABS(PA%IOR))
   CASE(1) ; L1=PA%JG1 ; L2=PA%JG2 ; N1=PA%KG1 ; N2=PA%KG2 ; NX=1; NY=(L2-L1); NZ=(N2-N1)
   CASE(2) ; L1=PA%IG1 ; L2=PA%IG2 ; N1=PA%KG1 ; N2=PA%KG2 ; NX=(L2-L1); NY=1; NZ=(N2-N1)
   CASE(3) ; L1=PA%IG1 ; L2=PA%IG2 ; N1=PA%JG1 ; N2=PA%JG2 ; NX=(L2-L1); NY=(N2-N1); NZ=1
END SELECT
NPOINTS = (L2-L1+2)*(N2-N1+2)
NCELLS = (L2-L1+1)*(N2-N1+1)
ALLOCATE(X_PTS(NPOINTS))
ALLOCATE(Y_PTS(NPOINTS))
ALLOCATE(Z_PTS(NPOINTS))
ALLOCATE(CONNECT(NCELLS*4))
ALLOCATE(OFFSETS(NCELLS))
ALLOCATE(VTKC_TYPE(NCELLS))
IFACT = 1
SELECT CASE(ABS(PA%IOR))
   CASE(1)
      DO K = PA%K1,PA%K2
         DO J = PA%J1,PA%J2
            X_PTS(IFACT)=REAL(MESHES(NM)%X(PA%I1),FB)
            Y_PTS(IFACT)=REAL(MESHES(NM)%Y(J),FB)
            Z_PTS(IFACT)=REAL(MESHES(NM)%Z(K),FB)
            IFACT = IFACT + 1
         ENDDO
      ENDDO
   CASE(2)
      DO K = PA%K1,PA%K2
         DO I = PA%I1,PA%I2
            X_PTS(IFACT)=REAL(MESHES(NM)%X(I),FB)
            Y_PTS(IFACT)=REAL(MESHES(NM)%Y(PA%J1),FB)
            Z_PTS(IFACT)=REAL(MESHES(NM)%Z(K),FB)
            IFACT = IFACT + 1
         ENDDO
      ENDDO
   CASE(3)
      DO J = PA%J1,PA%J2
         DO I = PA%I1,PA%I2
            X_PTS(IFACT)=REAL(MESHES(NM)%X(I),FB)
            Y_PTS(IFACT)=REAL(MESHES(NM)%Y(J),FB)
            Z_PTS(IFACT)=REAL(MESHES(NM)%Z(PA%K1),FB)
            IFACT = IFACT + 1
         ENDDO
      ENDDO
END SELECT

! Fill cell data

IFACT = 0
DO I = 1, (L2-L1+1)
   DO J = 1, (N2-N1+1)
      CONNECT((IFACT)*4+1) = (L2-L1+2)*(J-1)+(I-1)
      CONNECT((IFACT)*4+2) = (L2-L1+2)*(J-1)+(I)
      CONNECT((IFACT)*4+3) = (L2-L1+2)*(J)+(I-1)
      CONNECT((IFACT)*4+4) = (L2-L1+2)*(J)+(I)
      IFACT = IFACT+1
   ENDDO
ENDDO

DO I=1,NCELLS
   OFFSETS(I) = (I)*4_IB32
   VTKC_TYPE(I) = 8_IB8
ENDDO

ENDSUBROUTINE BUILD_VTK_SOLID_PHASE_GEOMETRY

!> \brief Report whether one face of an obstruction belongs in the VTKHDF geometry
!>
!> The geometry file is built from the obstruction list rather than from the boundary
!> PATCHes.  A PATCH is only created where an obstruction face abuts a gas cell of the
!> same mesh, so a face lying in a mesh interface plane has none, and leaving it out
!> would open a seam in the rendered solid.  EXPOSED_FACE_INDEX marks the faces that
!> abut gas or a mesh boundary and is what the .smv file hands Smokeview, so keying off
!> it here makes the two renderings agree.  Faces permanently covered by another
!> obstruction stay unset and remain hidden.
!>
!> \param OB Obstruction
!> \param IOR Orientation index of the face

LOGICAL FUNCTION VTK_OBST_FACE_DRAWN(OB,IOR)

TYPE(OBSTRUCTION_TYPE), INTENT(IN) :: OB
INTEGER, INTENT(IN) :: IOR
INTEGER :: FI

VTK_OBST_FACE_DRAWN = .FALSE.
IF (OB%HIDDEN) RETURN
FI = ABS(IOR)*2 ; IF (IOR<0) FI = FI-1
IF (OB%EXPOSED_FACE_INDEX(FI)/=1) RETURN

! A mesh boundary can clip an obstruction to zero cells thick, leaving a copy whose
! faces coincide with ones the neighboring mesh draws in full.  Leave those out.  An
! obstruction the user made zero cells thick is flagged THIN and is still drawn.

IF (.NOT.OB%THIN) THEN
   SELECT CASE(ABS(IOR))
      CASE(1) ; IF (OB%I1==OB%I2) RETURN
      CASE(2) ; IF (OB%J1==OB%J2) RETURN
      CASE(3) ; IF (OB%K1==OB%K2) RETURN
   END SELECT
ENDIF

! Skip faces of zero area, which span no cells

SELECT CASE(ABS(IOR))
   CASE(1) ; IF (OB%J2<=OB%J1 .OR. OB%K2<=OB%K1) RETURN
   CASE(2) ; IF (OB%I2<=OB%I1 .OR. OB%K2<=OB%K1) RETURN
   CASE(3) ; IF (OB%I2<=OB%I1 .OR. OB%J2<=OB%J1) RETURN
END SELECT

VTK_OBST_FACE_DRAWN = .TRUE.

END FUNCTION VTK_OBST_FACE_DRAWN


!> \brief Describe one face of an obstruction as a PATCH
!>
!> BUILD_VTK_SOLID_PHASE_GEOMETRY works from a PATCH, so an obstruction face is handed
!> to it as one.  The node indices are collapsed onto the plane of the face and the gas
!> cell ranges span the two directions the face extends in.
!>
!> \param OB Obstruction
!> \param IOR Orientation index of the face
!> \param PA PATCH descriptor to fill

SUBROUTINE SET_VTK_OBST_FACE_PATCH(OB,IOR,PA)

TYPE(OBSTRUCTION_TYPE), INTENT(IN) :: OB
INTEGER, INTENT(IN) :: IOR
TYPE(PATCH_TYPE), INTENT(OUT) :: PA

PA%IOR = IOR
PA%I1 = OB%I1 ; PA%I2 = OB%I2 ; PA%IG1 = OB%I1+1 ; PA%IG2 = OB%I2
PA%J1 = OB%J1 ; PA%J2 = OB%J2 ; PA%JG1 = OB%J1+1 ; PA%JG2 = OB%J2
PA%K1 = OB%K1 ; PA%K2 = OB%K2 ; PA%KG1 = OB%K1+1 ; PA%KG2 = OB%K2

SELECT CASE(IOR)
   CASE(-1) ; PA%I2 = OB%I1
   CASE( 1) ; PA%I1 = OB%I2
   CASE(-2) ; PA%J2 = OB%J1
   CASE( 2) ; PA%J1 = OB%J2
   CASE(-3) ; PA%K2 = OB%K1
   CASE( 3) ; PA%K1 = OB%K2
END SELECT

END SUBROUTINE SET_VTK_OBST_FACE_PATCH


!> \brief Convert an FDS triangulated surface into VTK triangles
!>
!> \param VERTS Vertex coordinates, three per vertex
!> \param FACES Vertex indices, three per face
!> \param NCELLS Number of cells (out)
!> \param NPOINTS Number of points (out)
!> \param X_PTS Point x coordinates, allocated here (out)
!> \param Y_PTS Point y coordinates, allocated here (out)
!> \param Z_PTS Point z coordinates, allocated here (out)
!> \param CONNECT Point indices of each cell, allocated here (out)
!> \param OFFSETS Where each cell starts in CONNECT, allocated here (out)
!> \param VTKC_TYPE VTK cell type of each cell, allocated here (out)

SUBROUTINE BUILD_VTK_GEOM_GEOMETRY(VERTS, FACES, NCELLS, NPOINTS,&
                                   X_PTS, Y_PTS, Z_PTS, CONNECT, OFFSETS, VTKC_TYPE)

REAL(FB), ALLOCATABLE, DIMENSION(:), INTENT(IN) :: VERTS
INTEGER, ALLOCATABLE, DIMENSION(:), INTENT(IN) :: FACES
REAL(FB), ALLOCATABLE, DIMENSION(:) :: X_PTS, Y_PTS, Z_PTS
INTEGER(IB32), ALLOCATABLE, DIMENSION(:) :: CONNECT, OFFSETS
INTEGER(IB8), ALLOCATABLE, DIMENSION(:) :: VTKC_TYPE
INTEGER :: I
INTEGER :: NPOINTS, NCELLS, NFACES

NPOINTS = SIZE(VERTS)/3
NCELLS = SIZE(FACES)/3
NFACES = SIZE(FACES)

ALLOCATE(X_PTS(NPOINTS))
ALLOCATE(Y_PTS(NPOINTS))
ALLOCATE(Z_PTS(NPOINTS))
ALLOCATE(CONNECT(NCELLS*3))
ALLOCATE(OFFSETS(NCELLS))
ALLOCATE(VTKC_TYPE(NCELLS))

DO I=1,NPOINTS
   X_PTS(I) = VERTS((I-1)*3+1)
   Y_PTS(I) = VERTS((I-1)*3+2)
   Z_PTS(I) = VERTS((I-1)*3+3)
ENDDO

DO I=1,NCELLS
   OFFSETS(I) = (I)*3_IB32
   VTKC_TYPE(I) = 5_IB8
   CONNECT(3*(I-1)+1) = FACES(3*(I-1)+1)-1
   CONNECT(3*(I-1)+2) = FACES(3*(I-1)+2)-1
   CONNECT(3*(I-1)+3) = FACES(3*(I-1)+3)-1
ENDDO

ENDSUBROUTINE BUILD_VTK_GEOM_GEOMETRY


!> \brief Release the arrays returned by the geometry builders
!>
!> \param X_PTS Point x coordinates
!> \param Y_PTS Point y coordinates
!> \param Z_PTS Point z coordinates
!> \param OFFSETS Where each cell starts in CONNECT
!> \param VTKC_TYPE VTK cell type of each cell
!> \param CONNECT Point indices of each cell

SUBROUTINE DEALLOCATE_VTK_GAS_PHASE_GEOMETRY(X_PTS,Y_PTS,Z_PTS,OFFSETS,VTKC_TYPE,CONNECT)

REAL(FB), DIMENSION(:), ALLOCATABLE :: X_PTS, Y_PTS, Z_PTS
INTEGER(IB32), DIMENSION(:), ALLOCATABLE :: CONNECT, OFFSETS
INTEGER(IB8), DIMENSION(:), ALLOCATABLE :: VTKC_TYPE

DEALLOCATE(VTKC_TYPE)
DEALLOCATE(OFFSETS)
DEALLOCATE(CONNECT)
DEALLOCATE(X_PTS)
DEALLOCATE(Y_PTS)
DEALLOCATE(Z_PTS)

ENDSUBROUTINE DEALLOCATE_VTK_GAS_PHASE_GEOMETRY


!> \brief Build the file-access property list used for every VTKHDF file
!>
!> \param PLIST_ID File access property list (out)
!> \param COMM Processes that open the file, all of them if absent
!>
!> Collective metadata I/O is the important part.  By default every rank independently
!> reads the same superblock, group and object-header blocks when a file or dataset is
!> opened, and independently writes the same metadata when one is created, which turns
!> into a read/write storm on the same file offsets as the rank count grows.  With
!> collective metadata operations rank 0 does the I/O and broadcasts.  The larger metadata
!> block size trades a little file space for far fewer, larger metadata transfers.

SUBROUTINE GET_VTK_FAPL(PLIST_ID,COMM)

INTEGER(HID_T), INTENT(OUT) :: PLIST_ID
TYPE(MPI_COMM), INTENT(IN), OPTIONAL :: COMM
INTEGER :: ERROR

CALL H5PCREATE_F(H5P_FILE_ACCESS_F, PLIST_ID, ERROR)

! On a single process there is nothing to coordinate, and the MPI-IO driver is not free:
! it turns every flush into an MPI_File_sync and routes every write through its collective
! machinery.  HDF5's default driver does the same work without any of that.

IF (N_MPI_PROCESSES>1) THEN
   IF (PRESENT(COMM)) THEN
      CALL H5PSET_FAPL_MPIO_F(PLIST_ID, COMM, MPI_INFO_NULL, ERROR)
   ELSE
      CALL H5PSET_FAPL_MPIO_F(PLIST_ID, MPI_COMM_WORLD, MPI_INFO_NULL, ERROR)
   ENDIF
   CALL H5PSET_ALL_COLL_METADATA_OPS_F(PLIST_ID, .TRUE., ERROR)
   CALL H5PSET_COLL_METADATA_WRITE_F(PLIST_ID, .TRUE., ERROR)
ENDIF
CALL H5PSET_META_BLOCK_SIZE_F(PLIST_ID, VTK_META_BLOCK_SIZE, ERROR)

END SUBROUTINE GET_VTK_FAPL


!> \brief Create a single time VTKHDF file and open its groups
!>
!> \param FILENAME Name of the file to create
!> \param FILE_ID HDF5 file identifier (out)
!> \param PLIST_ID Data transfer property list shared by writes to this file (out)
!> \param GROUP_ID1 VTKHDF group (out)
!> \param GROUP_ID2 VTKHDF/CellData group (out)
!> \param GROUP_ID3 VTKHDF/FieldData group (out)
!> \param GROUP_ID4 VTKHDF/PointData group (out)
!>
!> Used for output that does not vary over time, such as the geometry file.

SUBROUTINE CREATE_OPEN_VTKHDF(FILENAME,&
                       FILE_ID, PLIST_ID, GROUP_ID1,GROUP_ID2,GROUP_ID3,GROUP_ID4)
   CHARACTER(*), INTENT(IN) :: FILENAME
   INTEGER(HID_T), INTENT(OUT) :: FILE_ID, PLIST_ID       ! Identifiers
   INTEGER(HID_T), INTENT(OUT) :: GROUP_ID1,GROUP_ID2,GROUP_ID3,GROUP_ID4 ! Group identifier
   INTEGER  :: ERROR                    !< IO Error status.
   INTEGER(KIND=MPI_INTEGER_KIND) :: MPI_SIZE, MPI_RANK, MPIERROR
   INTEGER(HSIZE_T) :: VER(2)
   INTEGER(HSIZE_T), DIMENSION(1) :: DATA_DIMS    ! Attribute dimension

   CALL MPI_COMM_SIZE(MPI_COMM_WORLD, MPI_SIZE, MPIERROR)
   CALL MPI_COMM_RANK(MPI_COMM_WORLD, MPI_RANK, MPIERROR)

   ! Setup file access property list with parallel I/O access.
   CALL GET_VTK_FAPL(PLIST_ID)

   ! Create the file collectively.
   CALL H5FCREATE_F(FILENAME, H5F_ACC_TRUNC_F, FILE_ID, ERROR, ACCESS_PRP = PLIST_ID)
   CALL H5PCLOSE_F(PLIST_ID, ERROR)

   ! Create VTKHDF groups
   CALL H5GCREATE_F(FILE_ID, "VTKHDF", GROUP_ID1, ERROR)
   CALL H5GCREATE_F(FILE_ID, "VTKHDF/CellData", GROUP_ID2, ERROR)
   CALL H5GCREATE_F(FILE_ID, "VTKHDF/FieldData", GROUP_ID3, ERROR)
   CALL H5GCREATE_F(FILE_ID, "VTKHDF/PointData", GROUP_ID4, ERROR)

   ! Add VTKHDF header information
   VER = 2_HSIZE_T
   DATA_DIMS = 1_HSIZE_T
   CALL ADD_VERSION(GROUP_ID1,VER(1),1,"Version",VER)
   CALL ADD_ATTRIBUTE_CHAR(GROUP_ID1,DATA_DIMS,"Type","UnstructuredGrid",16_SIZE_T)

END SUBROUTINE CREATE_OPEN_VTKHDF


!> \brief Create a time series VTKHDF file and open its groups
!>
!> \param FILENAME Name of the file to create
!> \param FILE_ID HDF5 file identifier (out)
!> \param PLIST_ID Data transfer property list shared by writes to this file (out)
!> \param G1 VTKHDF group (out)
!> \param G2 VTKHDF/CellData group (out)
!> \param G3 VTKHDF/FieldData group (out)
!> \param G4 VTKHDF/PointData group (out)
!> \param G5 VTKHDF/Steps group (out)
!> \param G6 VTKHDF/Steps/CellDataOffsets group (out)
!> \param G7 VTKHDF/Steps/PointDataOffsets group (out)
!> \param COMM Processes that open the file, all of them if absent
!>
!> The Steps groups are what make the file temporal: each output time appends one
!> entry to the arrays under them saying where that step's data begins.

SUBROUTINE CREATE_OPEN_VTKHDF_SERIES(FILENAME,FILE_ID,PLIST_ID,G1,G2,G3,G4,G5,G6,G7,COMM)
   CHARACTER(*), INTENT(IN) :: FILENAME
   TYPE(MPI_COMM), INTENT(IN), OPTIONAL :: COMM
   INTEGER(HID_T), INTENT(OUT) :: FILE_ID        ! Identifiers
   INTEGER(HID_T), INTENT(INOUT) :: PLIST_ID       ! Identifiers
   INTEGER(HID_T), INTENT(OUT) :: G1,G2,G3,G4,G5,G6,G7 ! Group identifier
   INTEGER  :: ERROR                    !< IO Error status.
   INTEGER(KIND=MPI_INTEGER_KIND) :: MPI_SIZE, MPI_RANK, MPIERROR
   INTEGER(HSIZE_T) :: VER(2)
   INTEGER(HSIZE_T), DIMENSION(1) :: DATA_DIMS    ! Attribute dimension

   CALL MPI_COMM_SIZE(MPI_COMM_WORLD, MPI_SIZE, MPIERROR)
   CALL MPI_COMM_RANK(MPI_COMM_WORLD, MPI_RANK, MPIERROR)

   ! Setup file access property list with parallel I/O access.
   CALL GET_VTK_FAPL(PLIST_ID,COMM)

   ! Create the file collectively.
   CALL H5FCREATE_F(FILENAME, H5F_ACC_TRUNC_F, FILE_ID, ERROR, ACCESS_PRP = PLIST_ID)
   CALL H5PCLOSE_F(PLIST_ID, ERROR)

   ! Create VTKHDF groups
   CALL H5GCREATE_F(FILE_ID, "VTKHDF", G1, ERROR)
   CALL H5GCREATE_F(FILE_ID, "VTKHDF/CellData", G2, ERROR)
   CALL H5GCREATE_F(FILE_ID, "VTKHDF/FieldData", G3, ERROR)
   CALL H5GCREATE_F(FILE_ID, "VTKHDF/PointData", G4, ERROR)
   CALL H5GCREATE_F(FILE_ID, "VTKHDF/Steps", G5, ERROR)
   CALL H5GCREATE_F(FILE_ID, "VTKHDF/Steps/CellDataOffsets", G6, ERROR)
   CALL H5GCREATE_F(FILE_ID, "VTKHDF/Steps/PointDataOffsets", G7, ERROR)

   ! Add VTKHDF header information
   VER = 2_HSIZE_T
   DATA_DIMS = 1_HSIZE_T
   CALL ADD_VERSION(G1,VER(1),1,"Version",VER)
   CALL ADD_ATTRIBUTE_CHAR(G1,DATA_DIMS,"Type","UnstructuredGrid",16_SIZE_T)

   DATA_DIMS = 1_HSIZE_T
   CALL ADD_ATTRIBUTE_INT(G5,DATA_DIMS,"NSteps",INT(NFRAMES,HID_T))

END SUBROUTINE CREATE_OPEN_VTKHDF_SERIES


!> \brief Reopen an existing time series VTKHDF file and its groups
!>
!> \param FILENAME Name of the file to open
!> \param FILE_ID HDF5 file identifier (out)
!> \param PLIST_ID Data transfer property list shared by writes to this file (out)
!> \param G1 VTKHDF group (out)
!> \param G2 VTKHDF/CellData group (out)
!> \param G3 VTKHDF/FieldData group (out)
!> \param G4 VTKHDF/PointData group (out)
!> \param G5 VTKHDF/Steps group (out)
!> \param G6 VTKHDF/Steps/CellDataOffsets group (out)
!> \param G7 VTKHDF/Steps/PointDataOffsets group (out)
!>
!> \param COMM Processes that open the file, all of them if absent
!>
!> FLUSH_VTKHDF reopens each file this way after closing it to write it out.

SUBROUTINE OPEN_VTKHDF_SERIES(FILENAME,FILE_ID,PLIST_ID,G1,G2,G3,G4,G5,G6,G7,COMM)
   CHARACTER(*), INTENT(IN) :: FILENAME
   TYPE(MPI_COMM), INTENT(IN), OPTIONAL :: COMM
   INTEGER(HID_T), INTENT(OUT) :: FILE_ID       ! Identifiers
   INTEGER(HID_T), INTENT(INOUT) :: PLIST_ID       ! Identifiers
   INTEGER(HID_T), INTENT(OUT) :: G1,G2,G3,G4,G5,G6,G7 ! Group identifier
   INTEGER  :: ERROR                    !< IO Error status.
   INTEGER(KIND=MPI_INTEGER_KIND) :: MPI_SIZE, MPI_RANK, MPIERROR

   CALL MPI_COMM_SIZE(MPI_COMM_WORLD, MPI_SIZE, MPIERROR)
   CALL MPI_COMM_RANK(MPI_COMM_WORLD, MPI_RANK, MPIERROR)

   ! Setup file access property list with parallel I/O access.
   CALL GET_VTK_FAPL(PLIST_ID,COMM)

   ! Create the file collectively.
   CALL H5FOPEN_F(FILENAME, H5F_ACC_RDWR_F, FILE_ID, ERROR, ACCESS_PRP = PLIST_ID)
   CALL H5PCLOSE_F(PLIST_ID, ERROR)

   ! Create VTKHDF groups
   CALL H5GOPEN_F(FILE_ID, "VTKHDF", G1, ERROR)
   CALL H5GOPEN_F(FILE_ID, "VTKHDF/CellData", G2, ERROR)
   CALL H5GOPEN_F(FILE_ID, "VTKHDF/FieldData", G3, ERROR)
   CALL H5GOPEN_F(FILE_ID, "VTKHDF/PointData", G4, ERROR)
   CALL H5GOPEN_F(FILE_ID, "VTKHDF/Steps", G5, ERROR)
   CALL H5GOPEN_F(FILE_ID, "VTKHDF/Steps/CellDataOffsets", G6, ERROR)
   CALL H5GOPEN_F(FILE_ID, "VTKHDF/Steps/PointDataOffsets", G7, ERROR)

END SUBROUTINE OPEN_VTKHDF_SERIES


!> \brief Close a single time VTKHDF file and its groups
!>
!> \param FILE_ID HDF5 file identifier
!> \param GROUP_ID1 VTKHDF group
!> \param GROUP_ID2 VTKHDF/CellData group
!> \param GROUP_ID3 VTKHDF/FieldData group
!> \param GROUP_ID4 VTKHDF/PointData group

SUBROUTINE CLOSE_VTKHDF(FILE_ID, GROUP_ID1,GROUP_ID2,GROUP_ID3,GROUP_ID4)
   INTEGER(HID_T), INTENT(IN) :: FILE_ID, GROUP_ID1,GROUP_ID2,GROUP_ID3,GROUP_ID4
   INTEGER  :: ERROR                    !< IO Error status.
   CALL VTK_DSET_CACHE_PURGE()
   CALL H5GCLOSE_F(GROUP_ID4, ERROR)
   CALL H5GCLOSE_F(GROUP_ID3, ERROR)
   CALL H5GCLOSE_F(GROUP_ID2, ERROR)
   CALL H5GCLOSE_F(GROUP_ID1, ERROR)
   CALL H5FCLOSE_F(FILE_ID, ERROR)
END SUBROUTINE CLOSE_VTKHDF

!> \brief Close a time series VTKHDF file and its groups
!>
!> \param FILE_ID HDF5 file identifier
!> \param G1 VTKHDF group
!> \param G2 VTKHDF/CellData group
!> \param G3 VTKHDF/FieldData group
!> \param G4 VTKHDF/PointData group
!> \param G5 VTKHDF/Steps group
!> \param G6 VTKHDF/Steps/CellDataOffsets group
!> \param G7 VTKHDF/Steps/PointDataOffsets group
!>
!> The cached dataset handles are closed first; HDF5 will not write a file out
!> completely while objects inside it are still open.

SUBROUTINE CLOSE_VTKHDF_SERIES(FILE_ID,G1,G2,G3,G4,G5,G6,G7)
   INTEGER(HID_T), INTENT(IN) :: FILE_ID, G1,G2,G3,G4,G5,G6,G7
   INTEGER  :: ERROR                    !< IO Error status.
   CALL VTK_DSET_CACHE_PURGE()
   CALL H5GCLOSE_F(G7, ERROR)
   CALL H5GCLOSE_F(G6, ERROR)
   CALL H5GCLOSE_F(G5, ERROR)
   CALL H5GCLOSE_F(G4, ERROR)
   CALL H5GCLOSE_F(G3, ERROR)
   CALL H5GCLOSE_F(G2, ERROR)
   CALL H5GCLOSE_F(G1, ERROR)
   CALL H5FCLOSE_F(FILE_ID, ERROR)
END SUBROUTINE CLOSE_VTKHDF_SERIES


!> \brief Give every process the sizes of every part of a VTKHDF UnstructuredGrid file
!>
!> \param PARTS Grids of this process's parts, in order
!> \param COUNTS Number of points, cells and connectivity ids of every part of every process (out)
!>
!> The parts of the file are numbered mesh by mesh, with the same number of parts for every
!> mesh, so the parts of this process follow on from those of the meshes below
!> LOWER_MESH_INDEX.  One sum over every process gives the sizes of every part, so every
!> process calls this, including those that do not open the file.

SUBROUTINE COUNT_MESH_PARTS(PARTS,COUNTS)

TYPE(VTK_PART_TYPE), DIMENSION(:), INTENT(IN) :: PARTS
INTEGER, DIMENSION(:,:), INTENT(OUT) :: COUNTS
INTEGER :: N_PARTS,FIRST,I,IERR

N_PARTS = SIZE(COUNTS,2)
FIRST   = (LOWER_MESH_INDEX-1)*(N_PARTS/NMESHES)

COUNTS = 0
DO I=1,SIZE(PARTS)
   COUNTS(:,FIRST+I) = (/PARTS(I)%NP,PARTS(I)%NC,PARTS(I)%NK/)
ENDDO
IF (N_MPI_PROCESSES>1) CALL MPI_ALLREDUCE(MPI_IN_PLACE,COUNTS,3*N_PARTS,MPI_INTEGER,MPI_SUM,MPI_COMM_WORLD,IERR)

END SUBROUTINE COUNT_MESH_PARTS


!> \brief Write the grid of a VTKHDF UnstructuredGrid file, one part per mesh or several
!>
!> \param G1 VTKHDF group of the file
!> \param CRP_LIST Dataset creation property list
!> \param PLIST_ID Data transfer property list
!> \param PARTS Grids of this process's parts, in order.  Their arrays are released here.
!> \param COUNTS Number of points, cells and connectivity ids of every part, from COUNT_MESH_PARTS
!> \param G_CELL Group for the cell colours, when the parts have them
!> \param LEAD This process writes the sizes of the parts.  Process 0 does if absent.
!>
!> Every dataset takes a single collective write, whatever the number of meshes.

SUBROUTINE WRITE_MESH_PARTS(G1,CRP_LIST,PLIST_ID,PARTS,COUNTS,G_CELL,LEAD)

INTEGER(HID_T), INTENT(IN) :: G1
INTEGER(HID_T), INTENT(INOUT) :: CRP_LIST,PLIST_ID
TYPE(VTK_PART_TYPE), DIMENSION(:), INTENT(INOUT) :: PARTS
INTEGER, DIMENSION(:,:), INTENT(IN) :: COUNTS
INTEGER(HID_T), INTENT(IN), OPTIONAL :: G_CELL
LOGICAL, INTENT(IN), OPTIONAL :: LEAD
INTEGER, DIMENSION(SIZE(PARTS)) :: P_START,P_COUNT,C_START,C_COUNT,K_START,K_COUNT,O_START,O_COUNT
INTEGER, DIMENSION(SIZE(COUNTS,2)) :: N_POINTS,N_CELLS,N_CONN,N_OFFSETS
INTEGER, DIMENSION(1) :: B_START,B_COUNT
INTEGER :: N_PARTS,N_LOCAL,FIRST,I,N,NB,IP,IC,IK,IO
INTEGER(HSIZE_T) :: BASE
TYPE(VTK_PART_TYPE) :: ALL

N_PARTS = SIZE(COUNTS,2)
N_LOCAL = SIZE(PARTS)
FIRST   = (LOWER_MESH_INDEX-1)*(N_PARTS/NMESHES)

N_POINTS  = COUNTS(1,:)
N_CELLS   = COUNTS(2,:)
N_CONN    = COUNTS(3,:)
N_OFFSETS = N_CELLS + 1

! Where the parts of this process go in each dataset, and the parts gathered into one buffer per dataset

DO I=1,N_LOCAL
   N = FIRST + I
   P_START(I) = SUM(N_POINTS(1:N-1)) ; P_COUNT(I) = N_POINTS(N)
   C_START(I) = SUM(N_CELLS(1:N-1))  ; C_COUNT(I) = N_CELLS(N)
   K_START(I) = SUM(N_CONN(1:N-1))   ; K_COUNT(I) = N_CONN(N)
   O_START(I) = C_START(I) + N - 1   ; O_COUNT(I) = N_OFFSETS(N)
ENDDO

ALLOCATE(ALL%VERTICES(3,MAX(1,SUM(P_COUNT))),ALL%CONNECT(MAX(1,SUM(K_COUNT))),ALL%OFFSETS(SUM(O_COUNT)),&
         ALL%TYPES(MAX(1,SUM(C_COUNT))))
IF (PRESENT(G_CELL)) ALLOCATE(ALL%COLORS(3,MAX(1,SUM(C_COUNT))))
IP = 0 ; IC = 0 ; IK = 0 ; IO = 0
DO I=1,N_LOCAL
   ASSOCIATE (P=>PARTS(I))
      IF (P%NP>0) ALL%VERTICES(:,IP+1:IP+P%NP) = P%VERTICES(:,1:P%NP)
      IF (P%NK>0) ALL%CONNECT(IK+1:IK+P%NK) = P%CONNECT(1:P%NK)
      IF (P%NC>0) THEN
         ALL%OFFSETS(IO+1:IO+P%NC+1) = P%OFFSETS(1:P%NC+1)
         ALL%TYPES(IC+1:IC+P%NC) = P%TYPES(1:P%NC)
         IF (PRESENT(G_CELL)) ALL%COLORS(:,IC+1:IC+P%NC) = P%COLORS(:,1:P%NC)
      ELSE
         ALL%OFFSETS(IO+1) = 0
      ENDIF
      IP = IP + P%NP ; IC = IC + P%NC ; IK = IK + P%NK ; IO = IO + P%NC + 1
      IF (ALLOCATED(P%VERTICES)) DEALLOCATE(P%VERTICES)
      IF (ALLOCATED(P%CONNECT))  DEALLOCATE(P%CONNECT)
      IF (ALLOCATED(P%OFFSETS))  DEALLOCATE(P%OFFSETS)
      IF (ALLOCATED(P%TYPES))    DEALLOCATE(P%TYPES)
      IF (ALLOCATED(P%COLORS))   DEALLOCATE(P%COLORS)
   END ASSOCIATE
ENDDO

NB = 0
IF (LEADS_FILE(LEAD)) NB = 1
B_START = 0
B_COUNT = N_PARTS
CALL APPEND_BLOCKS(G1,'NumberOfPoints',N_PARTS,N_PARTS,NB,B_START,B_COUNT,CRP_LIST,PLIST_ID,BASE,IDATA=N_POINTS)
CALL APPEND_BLOCKS(G1,'NumberOfCells',N_PARTS,N_PARTS,NB,B_START,B_COUNT,CRP_LIST,PLIST_ID,BASE,IDATA=N_CELLS)
CALL APPEND_BLOCKS(G1,'NumberOfConnectivityIds',N_PARTS,N_PARTS,NB,B_START,B_COUNT,CRP_LIST,PLIST_ID,BASE,IDATA=N_CONN)

CALL APPEND_POINTS(G1,'Points',VTK_STEP_CHUNK(N_POINTS),SUM(N_POINTS),N_LOCAL,P_START,P_COUNT,CRP_LIST,PLIST_ID,&
                   ALL%VERTICES)
CALL APPEND_BLOCKS(G1,'Connectivity',VTK_STEP_CHUNK(N_CONN),SUM(N_CONN),N_LOCAL,K_START,K_COUNT,CRP_LIST,PLIST_ID,BASE,&
                   IDATA=ALL%CONNECT)
CALL APPEND_BLOCKS(G1,'Offsets',VTK_STEP_CHUNK(N_OFFSETS),SUM(N_OFFSETS),N_LOCAL,O_START,O_COUNT,CRP_LIST,PLIST_ID,BASE,&
                   IDATA=ALL%OFFSETS)
CALL APPEND_BLOCKS(G1,'Types',VTK_STEP_CHUNK(N_CELLS),SUM(N_CELLS),N_LOCAL,C_START,C_COUNT,CRP_LIST,PLIST_ID,BASE,&
                   BDATA=ALL%TYPES)
IF (PRESENT(G_CELL)) CALL APPEND_POINTS(G_CELL,'Color',VTK_STEP_CHUNK(N_CELLS),SUM(N_CELLS),N_LOCAL,C_START,C_COUNT,&
                                        CRP_LIST,PLIST_ID,ALL%COLORS)

END SUBROUTINE WRITE_MESH_PARTS


!> \brief Is this the process that writes the values every process of a file shares?
!>
!> \param LEAD Whether this process leads the file, for a file with a communicator of its own.
!>        Process 0 leads the files every process opens.

LOGICAL FUNCTION LEADS_FILE(LEAD)
LOGICAL, INTENT(IN), OPTIONAL :: LEAD
IF (PRESENT(LEAD)) THEN
   LEADS_FILE = LEAD
ELSE
   LEADS_FILE = MY_RANK==0
ENDIF
END FUNCTION LEADS_FILE


!> \brief Build the part of mesh NM made of obstruction faces
!>
!> \param NM Mesh number
!> \param DRAWN_FACES Take every drawn face of every obstruction, with its colour, rather than the boundary patches
!> \param P The part (out)
!>
!> The faces are counted on a first pass and copied on a second, one quadrilateral per wall cell.

SUBROUTINE BUILD_OBST_PART(NM,DRAWN_FACES,P)

INTEGER, INTENT(IN) :: NM
LOGICAL, INTENT(IN) :: DRAWN_FACES
TYPE(VTK_PART_TYPE), INTENT(OUT) :: P
TYPE(MESH_TYPE), POINTER :: M
TYPE(OBSTRUCTION_TYPE), POINTER :: OB
TYPE(PATCH_TYPE), TARGET :: OB_PATCH
TYPE(PATCH_TYPE), POINTER :: PA
REAL(FB), ALLOCATABLE, DIMENSION(:) :: X_PTS,Y_PTS,Z_PTS
INTEGER(IB32), ALLOCATABLE, DIMENSION(:) :: CONNECT,OFFSETS
INTEGER(IB8), ALLOCATABLE, DIMENSION(:) :: TYPES
REAL(FB) :: COLOR(3)
INTEGER :: PASS,N,N_FACES,IOR,NC,NP,I

CALL POINT_TO_MESH(NM)
M => MESHES(NM)
N_FACES = M%N_PATCH
IF (DRAWN_FACES) N_FACES = 6*M%N_OBST

PASS_LOOP: DO PASS=1,2
   IF (PASS==2) THEN
      ALLOCATE(P%VERTICES(3,P%NP),P%CONNECT(P%NK),P%OFFSETS(P%NC+1),P%TYPES(P%NC))
      IF (DRAWN_FACES) ALLOCATE(P%COLORS(3,P%NC))
      P%OFFSETS(1) = 0
      P%NP = 0 ; P%NC = 0 ; P%NK = 0
   ENDIF
   FACE_LOOP: DO N=1,N_FACES
      IF (DRAWN_FACES) THEN
         OB => M%OBSTRUCTION((N-1)/6+1)
         IOR = MOD(N-1,6) - 3
         IF (IOR>=0) IOR = IOR + 1
         IF (.NOT.VTK_OBST_FACE_DRAWN(OB,IOR)) CYCLE FACE_LOOP
         CALL SET_VTK_OBST_FACE_PATCH(OB,IOR,OB_PATCH)
         PA => OB_PATCH
      ELSE
         PA => M%PATCH(N)
         IF (PA%OBST_INDEX<=0) CYCLE FACE_LOOP
      ENDIF
      CALL BUILD_VTK_SOLID_PHASE_GEOMETRY(NM,PA,NC,NP,X_PTS,Y_PTS,Z_PTS,CONNECT,OFFSETS,TYPES)
      IF (PASS==2) THEN
         P%VERTICES(1,P%NP+1:P%NP+NP) = X_PTS(1:NP)
         P%VERTICES(2,P%NP+1:P%NP+NP) = Y_PTS(1:NP)
         P%VERTICES(3,P%NP+1:P%NP+NP) = Z_PTS(1:NP)
         P%CONNECT(P%NK+1:P%NK+4*NC) = CONNECT(1:4*NC) + P%NP
         P%OFFSETS(P%NC+2:P%NC+NC+1) = OFFSETS(1:NC) + P%NK
         P%TYPES(P%NC+1:P%NC+NC) = TYPES(1:NC)
         IF (DRAWN_FACES) THEN
            IF (OB%RGB(1)==-1) THEN
               COLOR = REAL(SURFACE(OB%SURF_INDEX(IOR))%RGB,FB)/255._FB
            ELSE
               COLOR = REAL(OB%RGB,FB)/255._FB
            ENDIF
            DO I=P%NC+1,P%NC+NC
               P%COLORS(:,I) = COLOR
            ENDDO
         ENDIF
      ENDIF
      P%NP = P%NP + NP
      P%NC = P%NC + NC
      P%NK = P%NK + 4*NC
      CALL DEALLOCATE_VTK_GAS_PHASE_GEOMETRY(X_PTS,Y_PTS,Z_PTS,OFFSETS,TYPES,CONNECT)
   ENDDO FACE_LOOP
ENDDO PASS_LOOP

END SUBROUTINE BUILD_OBST_PART


!> \brief Build the part of mesh NM made of the triangulated faces of complex geometry
!>
!> \param NM Mesh number
!> \param WITH_COLORS Colour each triangle by its surface
!> \param P The part (out), empty when the mesh cuts no GEOM

SUBROUTINE BUILD_CFACE_PART(NM,WITH_COLORS,P)

INTEGER, INTENT(IN) :: NM
LOGICAL, INTENT(IN) :: WITH_COLORS
TYPE(VTK_PART_TYPE), INTENT(OUT) :: P
INTEGER :: NVERTS,NVERTS_CUTCELLS,NFACES,NFACES_CUTCELLS,I
INTEGER, ALLOCATABLE, DIMENSION(:) :: LOCATIONS,FACES,SURFIND,GEOMIND
REAL(FB), ALLOCATABLE, DIMENSION(:) :: VERTS,X_PTS,Y_PTS,Z_PTS
INTEGER(IB32), ALLOCATABLE, DIMENSION(:) :: OFFSETS

IF (MESHES(NM)%N_INTERNAL_CFACE_CELLS<=0) RETURN
CALL POINT_TO_MESH(NM)
CALL GET_GEOMSIZES('INBOUND_FACES',0,0,0,0,0,0,NVERTS,NVERTS_CUTCELLS,NFACES,NFACES_CUTCELLS)
IF (NVERTS<=0 .OR. NFACES<=0) RETURN

ALLOCATE(VERTS(3*NVERTS),FACES(3*NFACES),LOCATIONS(NFACES),SURFIND(NFACES),GEOMIND(NFACES))
CALL GET_GEOMINFO('INBOUND_FACES',0,0,0,0,0,0,NVERTS,NVERTS_CUTCELLS,NFACES,NFACES_CUTCELLS,&
                  VERTS,FACES,LOCATIONS,SURFIND=SURFIND,GEOMIND=GEOMIND)
CALL BUILD_VTK_GEOM_GEOMETRY(VERTS,FACES,P%NC,P%NP,X_PTS,Y_PTS,Z_PTS,P%CONNECT,OFFSETS,P%TYPES)
P%NK = 3*P%NC

ALLOCATE(P%VERTICES(3,P%NP),P%OFFSETS(P%NC+1))
P%VERTICES(1,:) = X_PTS(1:P%NP)
P%VERTICES(2,:) = Y_PTS(1:P%NP)
P%VERTICES(3,:) = Z_PTS(1:P%NP)
P%OFFSETS(1) = 0
P%OFFSETS(2:P%NC+1) = OFFSETS(1:P%NC)
IF (WITH_COLORS) THEN
   ALLOCATE(P%COLORS(3,P%NC))
   DO I=1,P%NC
      P%COLORS(:,I) = REAL(SURFACE(SURFIND(I))%RGB,FB)/255._FB
   ENDDO
ENDIF

DEALLOCATE(VERTS,FACES,LOCATIONS,SURFIND,GEOMIND,X_PTS,Y_PTS,Z_PTS,OFFSETS)

END SUBROUTINE BUILD_CFACE_PART


!> \brief Create the Smoke3D VTKHDF file and write its grid, one part per mesh

SUBROUTINE INITIALIZE_VTKHDF_SMOKE3D()

CHARACTER(FN_LENGTH) :: FILENAME
INTEGER, DIMENSION(3,NMESHES) :: COUNTS
TYPE(VTK_PART_TYPE), DIMENSION(LOWER_MESH_INDEX:UPPER_MESH_INDEX) :: PARTS
INTEGER :: NM

WRITE(FILENAME,'(A,A)') TRIM(VTK_DIR)//TRIM(CHID),'_SM3D.vtkhdf'
CALL CREATE_OPEN_VTKHDF_SERIES(FILENAME,HDF_SM3D_FILE_ID,HDF_SM3D_PLIST_ID,&
   HDF_SM3D_G1,HDF_SM3D_G2,HDF_SM3D_G3,HDF_SM3D_G4,HDF_SM3D_G5,HDF_SM3D_G6,HDF_SM3D_G7)

DO NM=LOWER_MESH_INDEX,UPPER_MESH_INDEX
   ASSOCIATE (P=>PARTS(NM))
      CALL BUILD_VTK_GAS_PHASE_GEOMETRY2(NM,P%NC,P%NP,P%VERTICES,P%CONNECT,P%OFFSETS,P%TYPES)
      P%NK = 8*P%NC
   END ASSOCIATE
ENDDO

CALL COUNT_MESH_PARTS(PARTS,COUNTS)
CALL WRITE_MESH_PARTS(HDF_SM3D_G1,HDF_SM3D_CRP_LIST,HDF_SM3D_PLIST_ID,PARTS,COUNTS)
ALLOCATE(HDF_SM3D_NPOINTS(NMESHES))
HDF_SM3D_NPOINTS = COUNTS(1,:)

END SUBROUTINE INITIALIZE_VTKHDF_SMOKE3D

!> \brief Write out the VTKHDF files written since the last flush, so that they are readable on disk
!>
!> HDF5 defers the superblock, group and object-header writes, so a run that is killed
!> without closing its files leaves them with no readable header.  This writes out each file
!> written since the last flush.  The files follow the DT_FLUSH clock of the other output
!> files, and every process calls this at the same time steps, because the work is collective.
!>
!> With MPI-IO, H5Fflush ends in an MPI_File_sync, an fsync on every process, which on many
!> file systems costs far more than the output itself.  So the files are closed instead,
!> which writes them out completely and hands the data to the operating system without
!> forcing it to disk, and reopened.  On a single process HDF5's default driver flushes
!> without a sync, so H5Fflush is cheaper there than reopening the files and their datasets.

SUBROUTINE FLUSH_VTKHDF

USE COMP_FUNCTIONS, ONLY : CURRENT_TIME
INTEGER :: II,N,ERROR
REAL(EB) :: TNOW

TNOW = CURRENT_TIME()

SINGLE_PROCESS_IF: IF (N_MPI_PROCESSES==1) THEN
   IF (SLCF_UNFLUSHED .AND. ALLOCATED(HDF_SLCF_FILE_ID)) THEN
      DO II=1,MESHES(1)%N_UNIQUE_SLCF
         IF (HDF_SLCF_IN(II)) CALL H5FFLUSH_F(HDF_SLCF_FILE_ID(II),H5F_SCOPE_GLOBAL_F,ERROR)
      ENDDO
   ENDIF
   IF (SM3D_UNFLUSHED .AND. N_SMOKE3D>0) CALL H5FFLUSH_F(HDF_SM3D_FILE_ID,H5F_SCOPE_GLOBAL_F,ERROR)
   IF (BNDF_UNFLUSHED) CALL H5FFLUSH_F(HDF_BNDF_FILE_ID,H5F_SCOPE_GLOBAL_F,ERROR)
   IF (PART_UNFLUSHED .AND. ALLOCATED(HDF_PART_FILE_ID)) THEN
      DO N=1,N_LAGRANGIAN_CLASSES
         CALL H5FFLUSH_F(HDF_PART_FILE_ID(N),H5F_SCOPE_GLOBAL_F,ERROR)
      ENDDO
   ENDIF
ELSE SINGLE_PROCESS_IF
   IF (SLCF_UNFLUSHED .AND. ALLOCATED(HDF_SLCF_FILE_ID)) THEN
      CALL CLOSE_VTKHDF_SLICE()
      CALL OPEN_VTKHDF_SLICE()
   ENDIF
   IF (SM3D_UNFLUSHED .AND. N_SMOKE3D>0) THEN
      CALL CLOSE_VTKHDF_SMOKE3D()
      CALL OPEN_VTKHDF_SMOKE3D()
   ENDIF
   IF (BNDF_UNFLUSHED) THEN
      CALL CLOSE_VTKHDF_BNDF()
      CALL OPEN_VTKHDF_BNDF()
   ENDIF
   IF (PART_UNFLUSHED .AND. ALLOCATED(HDF_PART_FILE_ID)) THEN
      CALL CLOSE_VTKHDF_PART()
      CALL OPEN_VTKHDF_PART()
   ENDIF
ENDIF SINGLE_PROCESS_IF

SLCF_UNFLUSHED = .FALSE.
SM3D_UNFLUSHED = .FALSE.
BNDF_UNFLUSHED = .FALSE.
PART_UNFLUSHED = .FALSE.

T_USED(7) = T_USED(7) + CURRENT_TIME() - TNOW

END SUBROUTINE FLUSH_VTKHDF


!> \brief Close the boundary VTKHDF file

SUBROUTINE CLOSE_VTKHDF_BNDF()
   CALL CLOSE_VTKHDF_SERIES(HDF_BNDF_FILE_ID,&
      HDF_BNDF_G1,HDF_BNDF_G2,HDF_BNDF_G3,HDF_BNDF_G4,HDF_BNDF_G5,HDF_BNDF_G6,HDF_BNDF_G7)
END SUBROUTINE CLOSE_VTKHDF_BNDF

!> \brief Close the Smoke3D VTKHDF file

SUBROUTINE CLOSE_VTKHDF_SMOKE3D()
   IF (N_SMOKE3D > 0) THEN
      CALL CLOSE_VTKHDF_SERIES(HDF_SM3D_FILE_ID,&
         HDF_SM3D_G1,HDF_SM3D_G2,HDF_SM3D_G3,HDF_SM3D_G4,HDF_SM3D_G5,HDF_SM3D_G6,HDF_SM3D_G7)
   ENDIF
END SUBROUTINE CLOSE_VTKHDF_SMOKE3D

!> \brief Close the slice VTKHDF files this process has open

SUBROUTINE CLOSE_VTKHDF_SLICE()
INTEGER :: IQ
   DO IQ=1,MESHES(1)%N_UNIQUE_SLCF
      IF (.NOT.HDF_SLCF_IN(IQ)) CYCLE
      CALL CLOSE_VTKHDF_SERIES(HDF_SLCF_FILE_ID(IQ),&
         HDF_SLCF_G1(IQ),HDF_SLCF_G2(IQ),HDF_SLCF_G3(IQ),HDF_SLCF_G4(IQ),&
         HDF_SLCF_G5(IQ),HDF_SLCF_G6(IQ),HDF_SLCF_G7(IQ))
   ENDDO
   DEALLOCATE(HDF_SLCF_FILE_ID)
   DEALLOCATE(HDF_SLCF_PLIST_ID)
   DEALLOCATE(HDF_SLCF_CRP_LIST)
   DEALLOCATE(HDF_SLCF_G1)
   DEALLOCATE(HDF_SLCF_G2)
   DEALLOCATE(HDF_SLCF_G3)
   DEALLOCATE(HDF_SLCF_G4)
   DEALLOCATE(HDF_SLCF_G5)
   DEALLOCATE(HDF_SLCF_G6)
   DEALLOCATE(HDF_SLCF_G7)
END SUBROUTINE CLOSE_VTKHDF_SLICE

!> \brief Reopen the boundary VTKHDF file

SUBROUTINE OPEN_VTKHDF_BNDF()
   CHARACTER(FN_LENGTH) :: FILENAME
   WRITE(FILENAME,'(A,A,A)') "",TRIM(VTK_DIR)//TRIM(CHID),'_BNDF.vtkhdf'
   ! Initialize HDF5 datafiles
   CALL OPEN_VTKHDF_SERIES(FILENAME,HDF_BNDF_FILE_ID,HDF_BNDF_PLIST_ID,&
      HDF_BNDF_G1,HDF_BNDF_G2,HDF_BNDF_G3,HDF_BNDF_G4,HDF_BNDF_G5,HDF_BNDF_G6,HDF_BNDF_G7)
END SUBROUTINE OPEN_VTKHDF_BNDF

!> \brief Reopen the Smoke3D VTKHDF file

SUBROUTINE OPEN_VTKHDF_SMOKE3D()
   CHARACTER(FN_LENGTH) :: FILENAME
   WRITE(FILENAME,'(A,A,A)') "",TRIM(VTK_DIR)//TRIM(CHID),'_SM3D.vtkhdf'
   CALL OPEN_VTKHDF_SERIES(FILENAME,HDF_SM3D_FILE_ID,HDF_SM3D_PLIST_ID,&
      HDF_SM3D_G1,HDF_SM3D_G2,HDF_SM3D_G3,HDF_SM3D_G4,HDF_SM3D_G5,HDF_SM3D_G6,HDF_SM3D_G7)
END SUBROUTINE OPEN_VTKHDF_SMOKE3D

!> \brief Reopen the slice VTKHDF files this process writes

SUBROUTINE OPEN_VTKHDF_SLICE()
CHARACTER(FN_LENGTH) :: FILENAME,SLCFNAME
INTEGER :: IQ
ALLOCATE(HDF_SLCF_FILE_ID(MESHES(1)%N_UNIQUE_SLCF))
ALLOCATE(HDF_SLCF_PLIST_ID(MESHES(1)%N_UNIQUE_SLCF))
ALLOCATE(HDF_SLCF_CRP_LIST(MESHES(1)%N_UNIQUE_SLCF))
ALLOCATE(HDF_SLCF_G1(MESHES(1)%N_UNIQUE_SLCF))
ALLOCATE(HDF_SLCF_G2(MESHES(1)%N_UNIQUE_SLCF))
ALLOCATE(HDF_SLCF_G3(MESHES(1)%N_UNIQUE_SLCF))
ALLOCATE(HDF_SLCF_G4(MESHES(1)%N_UNIQUE_SLCF))
ALLOCATE(HDF_SLCF_G5(MESHES(1)%N_UNIQUE_SLCF))
ALLOCATE(HDF_SLCF_G6(MESHES(1)%N_UNIQUE_SLCF))
ALLOCATE(HDF_SLCF_G7(MESHES(1)%N_UNIQUE_SLCF))
   UNIQUE_LOOPF: DO IQ=1,MESHES(1)%N_UNIQUE_SLCF
      IF (.NOT.HDF_SLCF_IN(IQ)) CYCLE UNIQUE_LOOPF
      SLCFNAME = MESHES(1)%UNIQUE_SLICE_NAMES(IQ)
      WRITE(FILENAME,'(A,A,A,A)') TRIM(VTK_DIR)//TRIM(CHID),'_',&
         TRIM(SLCFNAME),'.vtkhdf'
      CALL OPEN_VTKHDF_SERIES(FILENAME,HDF_SLCF_FILE_ID(IQ),HDF_SLCF_PLIST_ID(IQ),&
         HDF_SLCF_G1(IQ),HDF_SLCF_G2(IQ),HDF_SLCF_G3(IQ),HDF_SLCF_G4(IQ),&
         HDF_SLCF_G5(IQ),HDF_SLCF_G6(IQ),HDF_SLCF_G7(IQ),COMM=HDF_SLCF_COMM(IQ))
   ENDDO UNIQUE_LOOPF
END SUBROUTINE OPEN_VTKHDF_SLICE

!> \brief Index of the first slice of mesh NM that lies on a given unique slice plane
!>
!> \param NM Mesh number
!> \param SLCFNAME Name of the unique slice plane
!>
!> Returns 0 if no slice of the mesh lies on the plane.

INTEGER FUNCTION FIRST_SLICE_ON_PLANE(NM,SLCFNAME)
INTEGER, INTENT(IN) :: NM
CHARACTER(*), INTENT(IN) :: SLCFNAME
INTEGER :: N
FIRST_SLICE_ON_PLANE = 0
DO N=1,MESHES(NM)%N_SLCF
   IF (TRIM(MESHES(NM)%SLICE(N)%SLCF_NAME)/=TRIM(SLCFNAME)) CYCLE
   FIRST_SLICE_ON_PLANE = N
   RETURN
ENDDO
END FUNCTION FIRST_SLICE_ON_PLANE


!> \brief Create the VTKHDF file of one unique slice plane and write its grid, one part per mesh
!>
!> \param FILENAME File name
!> \param SLCFNAME Name of the unique slice plane
!> \param II Index of the unique slice plane
!>
!> A mesh the plane misses has an empty part, so that every file has one part per mesh.
!> Terrain slices are numbered in the order they appear in the mesh's slice list.
!>
!> Only the processes with points on the plane open the file, so that a plane crossing a few
!> meshes costs the other processes nothing at each output time.  They are given a communicator
!> of their own here.  A plane with no points at all is written by process 0, so that its file
!> still exists.

SUBROUTINE INITIALIZE_VTKHDF_SLICE(FILENAME,SLCFNAME,II)

CHARACTER(*), INTENT(IN) :: FILENAME,SLCFNAME
INTEGER, INTENT(IN) :: II
INTEGER, DIMENSION(3,NMESHES) :: COUNTS
TYPE(VTK_PART_TYPE), DIMENSION(LOWER_MESH_INDEX:UPPER_MESH_INDEX) :: PARTS
INTEGER :: NM,N,NN,NTSL,COLOR,COMM_RANK,IERR
TYPE(SLICE_TYPE), POINTER :: SLP

MESH_LOOP: DO NM=LOWER_MESH_INDEX,UPPER_MESH_INDEX
   IF (MESHES(NM)%EMPTY_UNIQUE_SLICE(II)) CYCLE MESH_LOOP
   N = FIRST_SLICE_ON_PLANE(NM,SLCFNAME)
   IF (N==0) CYCLE MESH_LOOP
   CALL POINT_TO_MESH(NM)
   NTSL = 0
   DO NN=1,N
      IF (SLICE(NN)%TERRAIN_SLICE) NTSL = NTSL + 1
   ENDDO
   SLP => SLICE(N)
   ASSOCIATE (P=>PARTS(NM))
      CALL BUILD_VTK_SLICE_GEOMETRY2(NM,SLP,NTSL,P%NC,P%NP,P%VERTICES,P%CONNECT,P%OFFSETS,P%TYPES)
      P%NK = P%OFFSETS(P%NC+1)
   END ASSOCIATE
ENDDO MESH_LOOP

CALL COUNT_MESH_PARTS(PARTS,COUNTS)
HDF_SLCF_G1_NPOINTS(II,:) = INT(COUNTS(1,:),IB32)
HDF_SLCF_G1_NCELLS(II,:)  = INT(COUNTS(2,:),IB32)

HDF_SLCF_IN(II) = ANY(COUNTS(1,LOWER_MESH_INDEX:UPPER_MESH_INDEX)>0)
IF (ALL(COUNTS(1,:)==0)) HDF_SLCF_IN(II) = MY_RANK==0
HDF_SLCF_LEAD(II) = HDF_SLCF_IN(II)
IF (N_MPI_PROCESSES>1) THEN
   COLOR = MPI_UNDEFINED
   IF (HDF_SLCF_IN(II)) COLOR = 1
   CALL MPI_COMM_SPLIT(MPI_COMM_WORLD,COLOR,MY_RANK,HDF_SLCF_COMM(II),IERR)
   IF (HDF_SLCF_IN(II)) THEN
      CALL MPI_COMM_RANK(HDF_SLCF_COMM(II),COMM_RANK,IERR)
      HDF_SLCF_LEAD(II) = COMM_RANK==0
   ENDIF
ELSE
   HDF_SLCF_COMM(II) = MPI_COMM_WORLD
ENDIF
IF (.NOT.HDF_SLCF_IN(II)) RETURN

CALL CREATE_OPEN_VTKHDF_SERIES(FILENAME,HDF_SLCF_FILE_ID(II),HDF_SLCF_PLIST_ID(II),&
   HDF_SLCF_G1(II),HDF_SLCF_G2(II),HDF_SLCF_G3(II),HDF_SLCF_G4(II),&
   HDF_SLCF_G5(II),HDF_SLCF_G6(II),HDF_SLCF_G7(II),COMM=HDF_SLCF_COMM(II))
CALL WRITE_MESH_PARTS(HDF_SLCF_G1(II),HDF_SLCF_CRP_LIST(II),HDF_SLCF_PLIST_ID(II),PARTS,COUNTS,&
                      LEAD=HDF_SLCF_LEAD(II))

END SUBROUTINE INITIALIZE_VTKHDF_SLICE


!> \brief Write the obstruction and terrain geometry to a single time VTKHDF file
!>
!> The geometry is written once, before the time loop, and is what ParaView draws
!> as the solid part of the scene.  Each mesh has two parts: the drawn faces of its
!> obstructions, then the triangles of the complex geometry it cuts.  Every cell carries
!> the colour of its surface.

SUBROUTINE WRITE_VTKHDF_GEOM_FILE()

USE COMP_FUNCTIONS, ONLY: CURRENT_TIME
INTEGER(HID_T) :: FILE_ID,PLIST_ID,CRP_LIST,G1,G2,G3,G4
CHARACTER(200) :: FILENAME
INTEGER, DIMENSION(3,2*NMESHES) :: COUNTS
TYPE(VTK_PART_TYPE), DIMENSION(2*LOWER_MESH_INDEX-1:2*UPPER_MESH_INDEX) :: PARTS
INTEGER :: NM
REAL(EB) :: TNOW

TNOW = CURRENT_TIME()

WRITE(FILENAME,'(A,A,A)') "",TRIM(CHID),'_GEOM.vtkhdf'
CALL CREATE_OPEN_VTKHDF(FILENAME,FILE_ID,PLIST_ID,G1,G2,G3,G4)

DO NM=LOWER_MESH_INDEX,UPPER_MESH_INDEX
   CALL BUILD_OBST_PART(NM,.TRUE.,PARTS(2*NM-1))
   CALL BUILD_CFACE_PART(NM,.TRUE.,PARTS(2*NM))
ENDDO
CALL COUNT_MESH_PARTS(PARTS,COUNTS)
CALL WRITE_MESH_PARTS(G1,CRP_LIST,PLIST_ID,PARTS,COUNTS,G_CELL=G2)

CALL CLOSE_VTKHDF(FILE_ID,G1,G2,G3,G4)
T_USED(7) = T_USED(7) + CURRENT_TIME() - TNOW

END SUBROUTINE WRITE_VTKHDF_GEOM_FILE


!> \brief Create the boundary VTKHDF file and write the patch geometry it will refer to
!>
!> \param FILENAME Name of the file to create
!>
!> Each mesh has two parts: the boundary patches of its obstructions, then the triangles of
!> the complex geometry it cuts.  NCELLS_VTK, NPOINTS_VTK and NCONNECTIONS_VTK keep the sizes
!> of every part for the writes of the boundary quantities, which get one extendible dataset
!> each, of cell or point data.

SUBROUTINE INITIALIZE_VTKHDF_BNDF(FILENAME)

CHARACTER(*), INTENT(IN) :: FILENAME
INTEGER, DIMENSION(3,2*NMESHES) :: COUNTS
TYPE(VTK_PART_TYPE), DIMENSION(2*LOWER_MESH_INDEX-1:2*UPPER_MESH_INDEX) :: PARTS
INTEGER(HID_T) :: DSET_ID
INTEGER(HSIZE_T), DIMENSION(1) :: CHUNK,EXTENT,MDIM
INTEGER :: NM,N,ERROR
TYPE(BOUNDARY_FILE_TYPE), POINTER :: BF

CALL CREATE_OPEN_VTKHDF_SERIES(FILENAME,HDF_BNDF_FILE_ID,HDF_BNDF_PLIST_ID,&
   HDF_BNDF_G1,HDF_BNDF_G2,HDF_BNDF_G3,HDF_BNDF_G4,HDF_BNDF_G5,HDF_BNDF_G6,HDF_BNDF_G7)

DO NM=LOWER_MESH_INDEX,UPPER_MESH_INDEX
   CALL BUILD_OBST_PART(NM,.FALSE.,PARTS(2*NM-1))
   CALL BUILD_CFACE_PART(NM,.FALSE.,PARTS(2*NM))
ENDDO
CALL COUNT_MESH_PARTS(PARTS,COUNTS)
CALL WRITE_MESH_PARTS(HDF_BNDF_G1,HDF_BNDF_CRP_LIST,HDF_BNDF_PLIST_ID,PARTS,COUNTS)

IF (.NOT.ALLOCATED(NCELLS_VTK)) ALLOCATE(NCELLS_VTK(2*NMESHES),NPOINTS_VTK(2*NMESHES),NCONNECTIONS_VTK(2*NMESHES))
NPOINTS_VTK      = INT(COUNTS(1,:),IB32)
NCELLS_VTK       = INT(COUNTS(2,:),IB32)
NCONNECTIONS_VTK = INT(COUNTS(3,:),IB32)

EXTENT = 0_HSIZE_T
MDIM = H5S_UNLIMITED_F
DO N=1,N_BNDF
   BF => BOUNDARY_FILE(N)
   IF (BF%CELL_CENTERED) THEN
      CHUNK = VTK_STEP_CHUNK(NCELLS_VTK)
      CALL PARALLEL_INIT(H5T_IEEE_F32LE,HDF_BNDF_G2,BF%SMOKEVIEW_LABEL(1:30),HDF_BNDF_CRP_LIST,1,CHUNK,EXTENT,DSET_ID,&
                         HDF_BNDF_PLIST_ID,MDIM)
   ELSE
      CHUNK = VTK_STEP_CHUNK(NPOINTS_VTK)
      CALL PARALLEL_INIT(H5T_IEEE_F32LE,HDF_BNDF_G4,BF%SMOKEVIEW_LABEL(1:30),HDF_BNDF_CRP_LIST,1,CHUNK,EXTENT,DSET_ID,&
                         HDF_BNDF_PLIST_ID,MDIM)
   ENDIF
   CALL VTK_DSET_RELEASE(DSET_ID,ERROR)
ENDDO

END SUBROUTINE INITIALIZE_VTKHDF_BNDF


!> \brief Return the shared collective data-transfer property list, creating it once
!> \brief Look up an already open dataset handle
!>
!> \param GROUP_ID Group the dataset lives in
!> \param SNAME Dataset name
!> \param DSET_ID Open handle, set only when the lookup succeeds

LOGICAL FUNCTION VTK_DSET_CACHE_FIND(GROUP_ID,SNAME,DSET_ID)
INTEGER(HID_T), INTENT(IN) :: GROUP_ID
CHARACTER(*), INTENT(IN) :: SNAME
INTEGER(HID_T), INTENT(OUT) :: DSET_ID
INTEGER :: I
DSET_ID = -1_HID_T
VTK_DSET_CACHE_FIND = .FALSE.
IF (LEN_TRIM(SNAME)>VTK_DSET_NAME_LEN) RETURN
DO I=1,VTK_DSET_CACHE_N
   IF (VTK_DSET_CACHE_GROUP(I)==GROUP_ID .AND. VTK_DSET_CACHE_NAME(I)==SNAME) THEN
      DSET_ID = VTK_DSET_CACHE_ID(I)
      VTK_DSET_CACHE_FIND = .TRUE.
      RETURN
   ENDIF
ENDDO
END FUNCTION VTK_DSET_CACHE_FIND


!> \brief Hand a newly opened dataset to the cache, which then owns it
!>
!> \param GROUP_ID Group the dataset lives in
!> \param SNAME Dataset name
!> \param DSET_ID Open handle

SUBROUTINE VTK_DSET_CACHE_ADD(GROUP_ID,SNAME,DSET_ID)
INTEGER(HID_T), INTENT(IN) :: GROUP_ID, DSET_ID
CHARACTER(*), INTENT(IN) :: SNAME
IF (LEN_TRIM(SNAME)>VTK_DSET_NAME_LEN) RETURN
IF (VTK_DSET_CACHE_N>=VTK_DSET_CACHE_MAX) RETURN
VTK_DSET_CACHE_N = VTK_DSET_CACHE_N + 1
VTK_DSET_CACHE_GROUP(VTK_DSET_CACHE_N) = GROUP_ID
VTK_DSET_CACHE_NAME(VTK_DSET_CACHE_N)  = SNAME
VTK_DSET_CACHE_ID(VTK_DSET_CACHE_N)    = DSET_ID
END SUBROUTINE VTK_DSET_CACHE_ADD


!> \brief Release a dataset handle obtained from PARALLEL_INIT
!>
!> \param DSET_ID Handle to release
!> \param ERROR HDF5 error flag
!>
!> Cached handles stay open until the file closes; anything else is closed here, so
!> call sites that open a dataset themselves still behave as they did.

SUBROUTINE VTK_DSET_RELEASE(DSET_ID,ERROR)
INTEGER(HID_T), INTENT(IN) :: DSET_ID
INTEGER, INTENT(OUT) :: ERROR
INTEGER :: I
ERROR = 0
DO I=1,VTK_DSET_CACHE_N
   IF (VTK_DSET_CACHE_ID(I)==DSET_ID) RETURN
ENDDO
CALL H5DCLOSE_F(DSET_ID, ERROR)
END SUBROUTINE VTK_DSET_RELEASE


!> \brief Close every cached dataset handle
!>
!> Called before a VTKHDF file closes.  The cache spans every VTKHDF file and they are
!> closed together, so there is nothing to gain from purging one file at a time.

SUBROUTINE VTK_DSET_CACHE_PURGE()
INTEGER :: I, ERROR
DO I=1,VTK_DSET_CACHE_N
   CALL H5DCLOSE_F(VTK_DSET_CACHE_ID(I), ERROR)
   VTK_DSET_CACHE_GROUP(I) = -1_HID_T
   VTK_DSET_CACHE_ID(I)    = -1_HID_T
   VTK_DSET_CACHE_NAME(I)  = ''
ENDDO
VTK_DSET_CACHE_N = 0
END SUBROUTINE VTK_DSET_CACHE_PURGE


!> \brief Is this one of the Steps bookkeeping groups?
!>
!> \param GROUP_ID Group to test
!>
!> The datasets under VTKHDF/Steps and VTKHDF/Steps/PointDataOffsets take one integer
!> per output time.  Running the filter pipeline over a whole chunk to add four bytes
!> costs more than the bytes are worth, and leaves the chunk dirty so every H5Fflush
!> compresses and writes it again.  Only called when a dataset is first created.

LOGICAL FUNCTION VTK_IS_STEPS_GROUP(GROUP_ID)
INTEGER(HID_T), INTENT(IN) :: GROUP_ID
CHARACTER(256) :: GNAME
INTEGER(SIZE_T) :: NAMELEN
INTEGER :: ERROR
GNAME = ''
CALL H5IGET_NAME_F(GROUP_ID, GNAME, INT(LEN(GNAME),SIZE_T), NAMELEN, ERROR)
VTK_IS_STEPS_GROUP = ERROR>=0 .AND. INDEX(GNAME,'/Steps')>0
END FUNCTION VTK_IS_STEPS_GROUP


!> \brief Return the data transfer property list shared by every VTKHDF write
!>
!> \param PLIST_ID Data transfer property list
!>
!> Created on first use and kept for the run.  Creating one per dataset access,
!> as this once did, leaked a property list on every write.

SUBROUTINE GET_VTK_DXPL(PLIST_ID)
   INTEGER(HID_T), INTENT(OUT) :: PLIST_ID
   INTEGER :: ERROR
   IF (VTK_DXPL_ID<0_HID_T) THEN
      CALL H5PCREATE_F(H5P_DATASET_XFER_F, VTK_DXPL_ID, ERROR)
      ! Collective transfer is meaningless, and rejected, without the MPI-IO driver
      IF (N_MPI_PROCESSES>1) CALL H5PSET_DXPL_MPIO_F(VTK_DXPL_ID, H5FD_MPIO_COLLECTIVE_F, ERROR)
   ENDIF
   PLIST_ID = VTK_DXPL_ID
END SUBROUTINE GET_VTK_DXPL


!> \brief Build the dataset creation property list shared by every VTKHDF dataset
!>
!> \param CRP_LIST Dataset creation property list, created here
!> \param RANK Dataset rank
!> \param CHUNK Chunk dimensions
!>
!> The shuffle filter transposes the bytes of each element so that deflate sees
!> runs of equal high-order bytes.  It costs almost nothing and is worth far more
!> than a higher deflate level on the geometry datasets, which are long runs of
!> slowly increasing integers: on an eight mesh 50x50x20 case it takes the
!> Connectivity dataset of the Smoke3D file from 3.8 MB to 0.2 MB.

SUBROUTINE GET_VTK_DCPL(CRP_LIST,RANK,CHUNK,TINY_CHUNK)
INTEGER(HID_T), INTENT(OUT) :: CRP_LIST
INTEGER, INTENT(IN) :: RANK
INTEGER(HSIZE_T), DIMENSION(RANK), INTENT(IN) :: CHUNK
LOGICAL, INTENT(IN) :: TINY_CHUNK
INTEGER :: ERROR
CALL H5PCREATE_F(H5P_DATASET_CREATE_F, CRP_LIST, ERROR)
IF (VTK_COMPRESSION_LEVEL>0 .AND. .NOT.TINY_CHUNK) THEN
   CALL H5PSET_SHUFFLE_F(CRP_LIST, ERROR)   ! must precede deflate in the filter pipeline
   CALL H5PSET_DEFLATE_F(CRP_LIST, VTK_COMPRESSION_LEVEL, ERROR)
ENDIF
CALL H5PSET_CHUNK_F(CRP_LIST, RANK, CHUNK, ERROR)
END SUBROUTINE GET_VTK_DCPL


!> \brief Clamp a requested chunk size into a range HDF5 handles efficiently
!>
!> \param RANK Dataset rank
!> \param DDIM Requested chunk dimensions
!> \param CHUNK Chunk dimensions to use (out)
!>
!> Callers ask for the chunk that suits how the dataset grows; this only caps it.

PURE SUBROUTINE VTK_CHUNK_DIMS(RANK,DDIM,CHUNK)
   INTEGER, INTENT(IN) :: RANK
   INTEGER(HSIZE_T), DIMENSION(*), INTENT(IN) :: DDIM
   INTEGER(HSIZE_T), DIMENSION(RANK), INTENT(OUT) :: CHUNK
   INTEGER :: I
   DO I=1,RANK
      CHUNK(I) = DDIM(I)
   ENDDO
   CHUNK(RANK) = MIN(MAX(CHUNK(RANK),1_HSIZE_T),VTK_CHUNK_MAX)
END SUBROUTINE VTK_CHUNK_DIMS


!> \brief Open, or create on first use, a dataset
!>
!> \param TYPE_ID HDF5 type of the dataset's elements
!> \param GROUP_ID Group the dataset lives in
!> \param SNAME Dataset name
!> \param CRP_LIST Dataset creation property list, used when the dataset is created
!> \param RANK Dataset rank
!> \param DDIM Requested chunk dimensions
!> \param CDIM Initial dataset dimensions
!> \param DSET_ID Open dataset handle (out)
!> \param PLIST_ID Data transfer property list for the write that follows (out)
!> \param MDIM Maximum dimensions, present when the dataset grows over time
!> \param NOFILTER Create the dataset without the filter pipeline
!>
!> The handle is cached, so later calls for the same dataset return it without touching the file.

SUBROUTINE PARALLEL_INIT(TYPE_ID, GROUP_ID, SNAME, CRP_LIST, RANK, DDIM, CDIM, DSET_ID, PLIST_ID, MDIM, NOFILTER)
INTEGER(HID_T), INTENT(IN) :: TYPE_ID, GROUP_ID
INTEGER(HID_T), INTENT(INOUT) :: CRP_LIST, PLIST_ID
INTEGER, INTENT(IN) :: RANK
INTEGER(HSIZE_T), DIMENSION(*), INTENT(IN) :: CDIM, DDIM
INTEGER(HSIZE_T), DIMENSION(*), INTENT(IN), OPTIONAL :: MDIM
LOGICAL, INTENT(IN), OPTIONAL :: NOFILTER
CHARACTER(LEN=*), INTENT(IN) :: SNAME
INTEGER(HID_T), INTENT(OUT) :: DSET_ID
INTEGER(HID_T) :: DATASPACE
INTEGER(HSIZE_T), DIMENSION(RANK) :: CHUNK
INTEGER :: ERROR
LOGICAL :: LINK_EXISTS, TINY_CHUNK

CALL GET_VTK_DXPL(PLIST_ID)
IF (VTK_DSET_CACHE_FIND(GROUP_ID, SNAME, DSET_ID)) RETURN
CALL H5LEXISTS_F(GROUP_ID, SNAME, LINK_EXISTS, ERROR)
IF (LINK_EXISTS) THEN
   CALL H5DOPEN_F(GROUP_ID, SNAME, DSET_ID, ERROR)
ELSE
   TINY_CHUNK = VTK_IS_STEPS_GROUP(GROUP_ID)
   IF (PRESENT(NOFILTER)) TINY_CHUNK = TINY_CHUNK .OR. NOFILTER
   IF (PRESENT(MDIM)) THEN
      CALL H5SCREATE_SIMPLE_F(RANK, CDIM, DATASPACE, ERROR, MDIM)
      CALL VTK_CHUNK_DIMS(RANK, DDIM, CHUNK)
   ELSE
      CALL H5SCREATE_SIMPLE_F(RANK, CDIM, DATASPACE, ERROR)
      CHUNK(1:RANK) = DDIM(1:RANK)
   ENDIF
   CALL GET_VTK_DCPL(CRP_LIST, RANK, CHUNK, TINY_CHUNK)
   CALL H5DCREATE_F(GROUP_ID, SNAME, TYPE_ID, DATASPACE, DSET_ID, ERROR, CRP_LIST)
   CALL H5PCLOSE_F(CRP_LIST, ERROR)
   CALL H5SCLOSE_F(DATASPACE, ERROR)
ENDIF
CALL VTK_DSET_CACHE_ADD(GROUP_ID, SNAME, DSET_ID)

END SUBROUTINE PARALLEL_INIT


!> \brief Append reals to the end of a rank one dataset
!>
!> \param DSET_ID Open dataset handle
!> \param PLIST_ID Data transfer property list
!> \param INDATA Values to append
!> \param N Number of values

SUBROUTINE APPEND_RANK1_DATASET_F32(DSET_ID,PLIST_ID,INDATA,N)
   INTEGER, INTENT(IN)     ::   N    ! Dataset rank
   REAL(FB), DIMENSION(N), INTENT(IN) :: INDATA
   INTEGER(HID_T), INTENT(INOUT) :: PLIST_ID  ! Memory identifiers
   INTEGER(HSIZE_T), DIMENSION(1) :: SIZE1, MDIM, CDIM, OFFSET, COUNT
   INTEGER(HID_T), INTENT(IN) :: DSET_ID  ! Memory identifiers
   INTEGER(HID_T) :: DATASPACE
   INTEGER     ::   ERROR ! Error flag

   COUNT = SIZE(INDATA)
   CALL H5DGET_SPACE_F(DSET_ID, DATASPACE, ERROR)
   CALL H5SGET_SIMPLE_EXTENT_DIMS_F(DATASPACE, CDIM, MDIM, ERROR)
   SIZE1 = CDIM(1)+COUNT
   OFFSET = CDIM
   CALL H5SCLOSE_F(DATASPACE, ERROR)
   CALL H5DSET_EXTENT_F(DSET_ID, SIZE1, ERROR)
   CALL PARALLEL_WRITE_F32(1, DSET_ID, PLIST_ID, OFFSET, COUNT, INDATA)
END SUBROUTINE APPEND_RANK1_DATASET_F32

!> \brief Write reals into a hyperslab of a dataset
!>
!> \param RANK Dataset rank
!> \param DSET_ID Open dataset handle
!> \param PLIST_ID Data transfer property list
!> \param OFFSET Where the hyperslab starts
!> \param COUNT Extent of the hyperslab
!> \param DATA Values to write

SUBROUTINE PARALLEL_WRITE_F32(RANK, DSET_ID,&
   PLIST_ID, OFFSET, COUNT, DATA)
   INTEGER(HID_T), INTENT(IN) :: DSET_ID, PLIST_ID  ! Memory identifiers
   INTEGER, INTENT(IN)     ::   RANK    ! Dataset rank
   INTEGER(HSIZE_T), DIMENSION(*), INTENT(IN) :: OFFSET, COUNT ! Attribute dimension
   REAL(FB), DIMENSION(*), INTENT(IN) :: DATA
   INTEGER     ::   ERROR ! Error flag
   INTEGER(HID_T) :: MEMSPACE, DATASPACE

   CALL H5SCREATE_SIMPLE_F (RANK, COUNT, MEMSPACE, ERROR)
   CALL H5DGET_SPACE_F(DSET_ID, DATASPACE, ERROR)
   CALL H5SSELECT_HYPERSLAB_F(DATASPACE, H5S_SELECT_SET_F, OFFSET, COUNT, ERROR)
   CALL H5DWRITE_F(DSET_ID, H5T_IEEE_F32LE, DATA, COUNT, ERROR,&
      MEM_SPACE_ID = MEMSPACE, FILE_SPACE_ID = DATASPACE, XFER_PRP = PLIST_ID)
   CALL H5SCLOSE_F(MEMSPACE, ERROR)
   CALL H5SCLOSE_F(DATASPACE, ERROR)
END SUBROUTINE PARALLEL_WRITE_F32


!> \brief Write the VTKHDF format version as an attribute
!>
!> \param GROUP_ID Group to attach the attribute to
!> \param ADIMS Attribute dimensions
!> \param ARANK Attribute rank
!> \param ANAME Attribute name
!> \param ATTR_DATA Version numbers

SUBROUTINE ADD_VERSION(GROUP_ID,ADIMS,ARANK,ANAME,ATTR_DATA)
   INTEGER(HID_T) :: ATTR_ID, ASPACE_ID, GROUP_ID             ! Identifiers
   INTEGER(HSIZE_T), DIMENSION(1), INTENT(IN) :: ADIMS        ! Attribute dimension
   INTEGER, INTENT(IN)     ::   ARANK                         ! Attribute rank
   INTEGER :: ERROR                                           ! Error flag
   CHARACTER(LEN=*), INTENT(IN) :: ANAME                      ! Attribute name
   INTEGER(HSIZE_T), DIMENSION(:), INTENT(IN) :: ATTR_DATA(:) ! Attribute data

   CALL H5SCREATE_SIMPLE_F(ARANK, ADIMS, ASPACE_ID, ERROR)
   CALL H5ACREATE_F(GROUP_ID, TRIM(ANAME), H5T_STD_I32LE, ASPACE_ID, ATTR_ID, ERROR)
   CALL H5AWRITE_F(ATTR_ID, H5T_STD_I32LE, ATTR_DATA, ADIMS, ERROR)
   CALL H5ACLOSE_F(ATTR_ID, ERROR)
   CALL H5SCLOSE_F(ASPACE_ID, ERROR)
END SUBROUTINE ADD_VERSION

!> \brief Write a 32 bit real attribute
!>
!> \param GROUP_ID Group to attach the attribute to
!> \param ADIMS Attribute dimensions
!> \param ARANK Attribute rank
!> \param ANAME Attribute name
!> \param ATTR_DATA Attribute values

SUBROUTINE ADD_ATTRIBUTE_F32(GROUP_ID,ADIMS,ARANK,ANAME,ATTR_DATA)
   INTEGER(HID_T) :: ATTR_ID, ASPACE_ID, GROUP_ID             ! Identifiers
   INTEGER(HSIZE_T), DIMENSION(1), INTENT(IN) :: ADIMS        ! Attribute dimension
   INTEGER, INTENT(IN)     ::   ARANK                         ! Attribute rank
   INTEGER :: ERROR                                           ! Error flag
   CHARACTER(LEN=*), INTENT(IN) :: ANAME                      ! Attribute name
   REAL(FB), DIMENSION(:), INTENT(IN) :: ATTR_DATA            ! Attribute data

   CALL H5SCREATE_SIMPLE_F(ARANK, ADIMS, ASPACE_ID, ERROR)
   CALL H5ACREATE_F(GROUP_ID, TRIM(ANAME), H5T_IEEE_F32LE, ASPACE_ID, ATTR_ID, ERROR)
   CALL H5AWRITE_F(ATTR_ID, H5T_IEEE_F32LE, ATTR_DATA, ADIMS, ERROR)
   CALL H5ACLOSE_F(ATTR_ID, ERROR)
   CALL H5SCLOSE_F(ASPACE_ID, ERROR)
END SUBROUTINE ADD_ATTRIBUTE_F32

!> \brief Write a character attribute
!>
!> \param GROUP_ID Group to attach the attribute to
!> \param DATA_DIMS Attribute dimensions
!> \param ANAME Attribute name
!> \param ATTR_DATA Attribute value
!> \param ALEN Length of the attribute string

SUBROUTINE ADD_ATTRIBUTE_CHAR(GROUP_ID,DATA_DIMS,ANAME,ATTR_DATA,ALEN)
   INTEGER(HID_T) :: ATTR_ID, ASPACE_ID, GROUP_ID, ATYPE_ID   ! Identifiers
   INTEGER(HSIZE_T), DIMENSION(1), INTENT(IN) :: DATA_DIMS    ! Attribute dimension
   INTEGER(SIZE_T), INTENT(IN) :: ALEN     ! Length of the attribute string
   INTEGER     ::   ERROR                                     ! Error flag
   CHARACTER(LEN=*), INTENT(IN) :: ANAME
   CHARACTER(LEN=*), INTENT(IN) :: ATTR_DATA

   CALL H5SCREATE_F(H5S_SCALAR_F, ASPACE_ID, ERROR)
   CALL H5TCOPY_F(H5T_NATIVE_CHARACTER, ATYPE_ID, ERROR)
   CALL H5TSET_SIZE_F(ATYPE_ID, ALEN, ERROR)
   CALL H5TSET_STRPAD_F(ATYPE_ID, H5T_STR_NULLPAD_F, ERROR)
   CALL H5ACREATE_F(GROUP_ID, TRIM(ANAME), ATYPE_ID, ASPACE_ID, ATTR_ID, ERROR)
   CALL H5AWRITE_F(ATTR_ID, ATYPE_ID, ATTR_DATA, DATA_DIMS, ERROR)
   CALL H5ACLOSE_F(ATTR_ID, ERROR)
   CALL H5TCLOSE_F(ATYPE_ID, ERROR)
   CALL H5SCLOSE_F(ASPACE_ID, ERROR)
END SUBROUTINE ADD_ATTRIBUTE_CHAR

!> \brief Write an integer attribute, replacing it if it is already there
!>
!> \param GROUP_ID Group to attach the attribute to
!> \param DATA_DIMS Attribute dimensions
!> \param ANAME Attribute name
!> \param ATTR_DATA Attribute value
!>
!> The number of output times written so far is kept this way, so it is rewritten
!> at every output time.

SUBROUTINE ADD_ATTRIBUTE_INT(GROUP_ID,DATA_DIMS,ANAME,ATTR_DATA)
   INTEGER(HID_T) :: ATTR_ID, ASPACE_ID, GROUP_ID   ! Identifiers
   INTEGER(HSIZE_T), DIMENSION(1), INTENT(IN) :: DATA_DIMS    ! Attribute dimension
   INTEGER     ::   ERROR                                     ! Error flag
   CHARACTER(LEN=*), INTENT(IN) :: ANAME
   INTEGER(HID_T), INTENT(IN) :: ATTR_DATA
   LOGICAL :: LINK_EXISTS

   CALL H5SCREATE_F(H5S_SCALAR_F, ASPACE_ID, ERROR)
   CALL H5AEXISTS_F(GROUP_ID, TRIM(ANAME), LINK_EXISTS, ERROR)
   IF (.NOT.LINK_EXISTS) THEN
      CALL H5ACREATE_F(GROUP_ID, TRIM(ANAME), H5T_STD_I64LE, ASPACE_ID, ATTR_ID, ERROR)
      CALL H5AWRITE_F(ATTR_ID, H5T_STD_I64LE, ATTR_DATA, DATA_DIMS, ERROR)
   ELSE
      CALL H5AOPEN_NAME_F(GROUP_ID, TRIM(ANAME), ATTR_ID, ERROR)
      CALL H5AWRITE_F(ATTR_ID, H5T_STD_I64LE, ATTR_DATA, DATA_DIMS, ERROR)
   ENDIF
   CALL H5ACLOSE_F(ATTR_ID, ERROR)
   CALL H5SCLOSE_F(ASPACE_ID, ERROR)
END SUBROUTINE ADD_ATTRIBUTE_INT

#endif


!> \brief The colour every particle of a class is drawn in
!>
!> \param N Particle class index
!>
!> Taken from the class, or from its surface when the class does not set one.  It does
!> not vary between particles of the class or over time, which is why the VTKHDF files
!> record it once rather than per point per output time.

FUNCTION GET_PART_CLASS_COLOR(N) RESULT(RGB)
INTEGER, INTENT(IN) :: N
REAL(FB), DIMENSION(3) :: RGB
TYPE(LAGRANGIAN_PARTICLE_CLASS_TYPE), POINTER :: LPC_LOCAL
LPC_LOCAL => LAGRANGIAN_PARTICLE_CLASS(N)
IF (LPC_LOCAL%RGB(1)==-1) THEN
   RGB = REAL(SURFACE(LPC_LOCAL%SURF_INDEX)%RGB,FB)/255._FB
ELSE
   RGB = REAL(LPC_LOCAL%RGB,FB)/255._FB
ENDIF
END FUNCTION GET_PART_CLASS_COLOR


!> \brief Write a Python script that loads the VTKHDF output into ParaView
!>
!> \param NMESHES Number of meshes
!>
!> The script finds the files next to itself, so it works whether ParaView is
!> running locally or against a remote server.

SUBROUTINE WRITE_PARAVIEW_STATE_FILE(NMESHES)
USE OUTPUT_CLOCKS
USE COMP_FUNCTIONS, ONLY: CURRENT_TIME

INTEGER, INTENT(IN) :: NMESHES
TYPE (MESH_TYPE), POINTER :: M
REAL(EB) :: CX,CY,CZ,XMN,XMX,YMN,YMX,ZMN,ZMX,CAM_R,CAM_D
INTEGER :: NM,N
REAL(FB) :: RGB_PART(3)
REAL(EB) :: TNOW

TNOW = CURRENT_TIME()

XMX = -HUGE(EB)
YMX = -HUGE(EB)
ZMX = -HUGE(EB)
XMN = HUGE(EB)
YMN = HUGE(EB)
ZMN = HUGE(EB)
DO NM=1,NMESHES
   CALL POINT_TO_MESH(NM)
   M => MESHES(NM)
   XMX = MAX(XMX, M%XF)
   XMN = MIN(XMN, M%XS)
   YMX = MAX(YMX, M%YF)
   YMN = MIN(YMN, M%YS)
   ZMX = MAX(ZMX, M%ZF)
   ZMN = MIN(ZMN, M%ZS)
ENDDO

CX = (XMX+XMN)/2
CY = (YMX+YMN)/2
CZ = (ZMX+ZMN)/2

! Stand the camera off along (-1,-1,1) far enough for the whole domain to be in
! frame.  _DisableFirstRenderCameraReset() below stops ParaView from framing the
! scene itself, so without an explicit position the camera is left at its default
! inside the domain and the view opens empty.
CAM_R = 0.5_EB*SQRT((XMX-XMN)**2+(YMX-YMN)**2+(ZMX-ZMN)**2)
IF (CAM_R<=0._EB) CAM_R = 1._EB
CAM_D = 3.9_EB*CAM_R/SQRT(3._EB)

OPEN(LU_PARAVIEW,FILE=FN_PARAVIEW,FORM='FORMATTED', STATUS='REPLACE',ACTION='WRITE')
WRITE(LU_PARAVIEW,'(A)') '#Script to import FDS generated data for visualization in Paraview'
WRITE(LU_PARAVIEW,'(A)') 'import os'

! ParaView takes a byte range lock when its HDF5 opens a file.  On Windows that makes
! the collective MPI-IO writes of a running case fail, and the case then hangs in the
! collective rather than stopping.  Turn the lock off before ParaView opens anything,
! so results can be viewed while the case is still running.  setdefault leaves an
! explicit setting from the user alone, and this only bites when HDF5 has not already
! been initialized in the session.

WRITE(LU_PARAVIEW,'(A)') 'os.environ.setdefault("HDF5_USE_FILE_LOCKING","FALSE")'
WRITE(LU_PARAVIEW,'(A)') 'import glob'
WRITE(LU_PARAVIEW,'(A)') "def writeSeries(files, times, outfile):"
WRITE(LU_PARAVIEW,'(A)') "    with open(outfile, 'w') as f:"
WRITE(LU_PARAVIEW,'(A,A,A,A,A)') '        f.write(',"'",&
                             '{\n  "file-series-version" : "1.0",\n  "files" : [',"'",')'
WRITE(LU_PARAVIEW,'(A)') "        for time, file in zip(times, files):"
WRITE(LU_PARAVIEW,'(A,A,A,A,A)') '            f.write(',"'",'    { "name" : "%s", "time" : %0.2f },\n',&
                              "'",'%(file, time))'
WRITE(LU_PARAVIEW,'(A)') "        f.write('    ]\n  }\n')"
WRITE(LU_PARAVIEW,'(A)') "def parseTimes(files, ext):"
WRITE(LU_PARAVIEW,'(A)') "    times = [float(file.split('_')[-1].split(ext)[0])/100 for file in files]"
WRITE(LU_PARAVIEW,'(A)') "    return times"

WRITE(LU_PARAVIEW,'(A,A,A)') "chid = '",TRIM(CHID),"'"
WRITE(LU_PARAVIEW,'(A)') 'T_Begin = 0.0'
IF (DT_VTK_SPECIFIED > 0) THEN
   WRITE(LU_PARAVIEW,'(A,F15.3)') 'T_End = ',(T_END-T_BEGIN)/DT_VTK_SPECIFIED
ELSE
   WRITE(LU_PARAVIEW,'(A,F15.3)') 'T_End = ',REAL(NFRAMES,FB)
ENDIF

WRITE(LU_PARAVIEW,'(A,F15.3,A,F15.3,A,F15.3,A)') 'CenterOfRotation = [',CX,',',CY,',',CZ,']'
WRITE(LU_PARAVIEW,'(A,F15.3,A,F15.3,A,F15.3,A)') 'CameraFocalPoint = [',CX,',',CY,',',CZ,']'
WRITE(LU_PARAVIEW,'(A,F15.3,A,F15.3,A,F15.3,A)') 'CameraPosition = [',CX-CAM_D,',',CY-CAM_D,',',CZ+CAM_D,']'
WRITE(LU_PARAVIEW,'(A)') 'diff = [abs(x-y) for x,y in zip(CenterOfRotation,CameraFocalPoint)]'
WRITE(LU_PARAVIEW,'(A)') 'if max(diff) < 0.1:'
WRITE(LU_PARAVIEW,'(A)') '    CameraFocalPoint[0] = CameraFocalPoint[0] + 0.1'
WRITE(LU_PARAVIEW,'(A)') '    CameraFocalPoint[1] = CameraFocalPoint[1] + 0.1'
WRITE(LU_PARAVIEW,'(A)') '    CameraFocalPoint[2] = CameraFocalPoint[2] + 0.1'
WRITE(LU_PARAVIEW,'(A)') 'CameraFocalPoint = [x+0.01 if (abs(x) < 0.01) else x for x in CameraFocalPoint]'
WRITE(LU_PARAVIEW,'(A)') 'import paraview'
WRITE(LU_PARAVIEW,'(A)') 'from paraview.simple import *'
WRITE(LU_PARAVIEW,'(A)') 'paraview.simple._DisableFirstRenderCameraReset()'
WRITE(LU_PARAVIEW,'(A)') 'version = paraview.simple.GetParaViewVersion()'
WRITE(LU_PARAVIEW,'(A)') 'version_num = version.major + version.minor/100'
WRITE(LU_PARAVIEW,'(A)') 'if version_num <= 5.11:'
WRITE(LU_PARAVIEW,'(A)') "    piecewisefunction = 'PiecewiseFunction'"
WRITE(LU_PARAVIEW,'(A)') "    axesactor = 'GridAxes3DActor'"
WRITE(LU_PARAVIEW,'(A)') "    gridaxesrep = 'GridAxesRepresentation'"
WRITE(LU_PARAVIEW,'(A)') "    polaraxesrep = 'PolarAxesRepresentation'"
WRITE(LU_PARAVIEW,'(A)') 'else:'
WRITE(LU_PARAVIEW,'(A)') "    piecewisefunction = 'Piecewise Function'"
WRITE(LU_PARAVIEW,'(A)') "    axesactor = 'Grid Axes 3D Actor'"
WRITE(LU_PARAVIEW,'(A)') "    gridaxesrep = 'Grid Axes Representation'"
WRITE(LU_PARAVIEW,'(A)') "    polaraxesrep = 'Polar Axes Representation'"
WRITE(LU_PARAVIEW,'(A)') 'materialLibrary1 = GetMaterialLibrary()'

WRITE(LU_PARAVIEW,'(A)') "renderView1 = CreateView('RenderView')"
WRITE(LU_PARAVIEW,'(A)') "renderView1.AxesGrid = axesactor"
WRITE(LU_PARAVIEW,'(A)') "renderView1.CenterOfRotation = CenterOfRotation"
WRITE(LU_PARAVIEW,'(A)') "renderView1.StereoType = 'Crystal Eyes'"
WRITE(LU_PARAVIEW,'(A)') "renderView1.CameraFocalPoint = CameraFocalPoint"
WRITE(LU_PARAVIEW,'(A)') "renderView1.CameraPosition = CameraPosition"
WRITE(LU_PARAVIEW,'(A)') "renderView1.CameraViewUp = [0.0, 0.0, 1.0]"
WRITE(LU_PARAVIEW,'(A)') "paraview.simple.LoadPalette('WhiteBackground')"
WRITE(LU_PARAVIEW,'(A)') "renderView1.BackEnd = 'OSPRay raycaster'"
WRITE(LU_PARAVIEW,'(A)') "renderView1.OSPRayMaterialLibrary = materialLibrary1"
WRITE(LU_PARAVIEW,'(A)') "SetActiveView(None)"
WRITE(LU_PARAVIEW,'(A)') "layout1 = CreateLayout(name='Layout #1')"
WRITE(LU_PARAVIEW,'(A)') "layout1.AssignView(0, renderView1)"
WRITE(LU_PARAVIEW,'(A)') "SetActiveView(renderView1)"
WRITE(LU_PARAVIEW,'(A)') "# ----------------------------------------------------------------"
WRITE(LU_PARAVIEW,'(A)') "# setup the data processing pipelines"
WRITE(LU_PARAVIEW,'(A)') "# ----------------------------------------------------------------"
WRITE(LU_PARAVIEW,'(A)') "remoteConnection = servermanager.ActiveConnection.IsRemote()"
WRITE(LU_PARAVIEW,'(A)') "if remoteConnection:"
WRITE(LU_PARAVIEW,'(A)') "    indir = r'"//TRIM(WORKING_DIR)//"'"
WRITE(LU_PARAVIEW,'(A)') "    sep = '/'"
WRITE(LU_PARAVIEW,'(A)') "    uri = servermanager.ActiveConnection.GetURI()"
WRITE(LU_PARAVIEW,'(A)') "else:"
WRITE(LU_PARAVIEW,'(A)') "    indir = os.path.dirname(os.path.realpath(__file__))"
WRITE(LU_PARAVIEW,'(A)') "    sep = os.sep"
WRITE(LU_PARAVIEW,'(A)') "    uri = None"
WRITE(LU_PARAVIEW,'(A)') "    # this script is written into VTK_DIR, so step back up to the case"
WRITE(LU_PARAVIEW,'(A)') "    # root and give indir the meaning it has for a remote connection"
WRITE(LU_PARAVIEW,'(A)') "    _rdir = r'"//TRIM(VTK_DIR)//"'.replace('/',sep).replace(chr(92),sep).strip(sep)"
WRITE(LU_PARAVIEW,'(A)') "    if _rdir and not os.path.isabs(_rdir) and indir.endswith(sep+_rdir):"
WRITE(LU_PARAVIEW,'(A)') "        indir = indir[:-(len(_rdir)+1)]"
WRITE(LU_PARAVIEW,'(A)') "rdir = r'"//TRIM(VTK_DIR)//"'"
WRITE(LU_PARAVIEW,'(A)') "if rdir == '':"
WRITE(LU_PARAVIEW,'(A)') "    namespace=indir+sep+chid"
WRITE(LU_PARAVIEW,'(A)') "else:"
WRITE(LU_PARAVIEW,'(A)') "    namespace=indir+sep+rdir+sep+chid"
WRITE(LU_PARAVIEW,'(A)') "pxm = servermanager.ProxyManager()"
WRITE(LU_PARAVIEW,'(A)') "directory_proxy = pxm.NewProxy('misc', 'ListDirectory')"
WRITE(LU_PARAVIEW,'(A)') "directory_proxy.List(indir+sep+rdir)"
WRITE(LU_PARAVIEW,'(A)') 'if version_num < 5.12:'
WRITE(LU_PARAVIEW,'(A)') "    directory_proxy.UpdatePropertyINFOrmation()"
WRITE(LU_PARAVIEW,'(A)') 'else:'
WRITE(LU_PARAVIEW,'(A)') "    directory_proxy.UpdatePropertyInformation()"
WRITE(LU_PARAVIEW,'(A,A)') "fileList = sorted(servermanager.VectorProperty(",&
                               "directory_proxy,directory_proxy.GetProperty('FileList')))"
WRITE(LU_PARAVIEW,'(A,A)') "directoryList = servermanager.VectorProperty(",&
                               "directory_proxy,directory_proxy.GetProperty('DirectoryList'))"
WRITE(LU_PARAVIEW,'(A)') "directory_proxy_root = pxm.NewProxy('misc', 'ListDirectory')"
WRITE(LU_PARAVIEW,'(A)') "directory_proxy_root.List(indir+sep)"
WRITE(LU_PARAVIEW,'(A)') 'if version_num < 5.12:'
WRITE(LU_PARAVIEW,'(A)') "    directory_proxy_root.UpdatePropertyINFOrmation()"
WRITE(LU_PARAVIEW,'(A)') 'else:'
WRITE(LU_PARAVIEW,'(A)') "    directory_proxy_root.UpdatePropertyInformation()"
WRITE(LU_PARAVIEW,'(A,A)') "fileList_root = sorted(servermanager.VectorProperty(",&
                               "directory_proxy_root,directory_proxy_root.GetProperty('FileList')))"
WRITE(LU_PARAVIEW,'(A,A)') "directoryList_root = servermanager.VectorProperty(",&
                               "directory_proxy_root,directory_proxy_root.GetProperty('DirectoryList'))"

WRITE(LU_PARAVIEW,'(A)') "# add geometry data"
WRITE(LU_PARAVIEW,'(A)') "if chid + '_GEOM.vtkhdf' in fileList_root:"
WRITE(LU_PARAVIEW,'(A,A)') "    geom = VTKHDFReader(registrationName='Geometry',",&
                      "FileName=[indir + sep + chid + '_GEOM.vtkhdf'])"
WRITE(LU_PARAVIEW,'(A)') "    geomDisplay = Show(geom, renderView1, 'UnstructuredGridRepresentation')"
WRITE(LU_PARAVIEW,'(A)') "    geomDisplay.MapScalars = 0"
WRITE(LU_PARAVIEW,'(A)') "    geomDisplay.Representation = 'Surface'"
WRITE(LU_PARAVIEW,'(A)') "    gcOLORTF2D = GetTransferFunction2D('Color')"
WRITE(LU_PARAVIEW,'(A)') "    geomColor = GetColorTransferFunction('Color')"
WRITE(LU_PARAVIEW,'(A)') "    geomColor.TransferFunction2D = gcOLORTF2D"
WRITE(LU_PARAVIEW,'(A)') "    geomColor.RGBPoints = [1.13, 0.23, 0.30, 0.75, 1.13, 0.87, 0.87, 0.87, 1.13, 0.71, 0.02, 0.15]"
WRITE(LU_PARAVIEW,'(A)') "    geomColor.ScalarRangeInitialized = 1.0"
WRITE(LU_PARAVIEW,'(A)') "    geomDisplay.ColorArrayName = ['CELLS', 'Color']"
WRITE(LU_PARAVIEW,'(A)') "    geomDisplay.LookupTable = geomColor"

WRITE(LU_PARAVIEW,'(A)') "# create a new 'STL Reader'"
WRITE(LU_PARAVIEW,'(A)') "if chid + '.stl' in fileList_root:"
WRITE(LU_PARAVIEW,'(A)') "    casestl = STLReader(registrationName='GeometrySTL', FileNames=[indir+sep+chid+'.stl'])"
WRITE(LU_PARAVIEW,'(A)') "    stlDisplay = Show(casestl, renderView1, 'GeometryRepresentation')"
WRITE(LU_PARAVIEW,'(A)') "    # trace defaults for the display properties."
WRITE(LU_PARAVIEW,'(A)') "    stlDisplay.Representation = 'Surface'"
WRITE(LU_PARAVIEW,'(A)') "    stlDisplay.ColorArrayName = [None, '']"
WRITE(LU_PARAVIEW,'(A)') "    stlDisplay.SelectTCoordArray = 'None'"
WRITE(LU_PARAVIEW,'(A)') "    stlDisplay.SelectNormalArray = 'None'"
WRITE(LU_PARAVIEW,'(A)') "    stlDisplay.SelectTangentArray = 'None'"
WRITE(LU_PARAVIEW,'(A)') "    stlDisplay.OSPRayScaleFunction = piecewisefunction"
WRITE(LU_PARAVIEW,'(A)') "    stlDisplay.SelectOrientationVectors = 'None'"
WRITE(LU_PARAVIEW,'(A)') "    stlDisplay.ScaleFactor = 1.5493113040924074"
WRITE(LU_PARAVIEW,'(A)') "    stlDisplay.SelectScaleArray = 'None'"
WRITE(LU_PARAVIEW,'(A)') "    stlDisplay.GlyphType = 'Arrow'"
WRITE(LU_PARAVIEW,'(A)') "    stlDisplay.GlyphTableIndexArray = 'None'"
WRITE(LU_PARAVIEW,'(A)') "    stlDisplay.GaussianRadius = 0.07746556520462036"
WRITE(LU_PARAVIEW,'(A)') "    stlDisplay.SetScaleArray = [None, '']"
WRITE(LU_PARAVIEW,'(A)') "    stlDisplay.ScaleTransferFunction = piecewisefunction"
WRITE(LU_PARAVIEW,'(A)') "    stlDisplay.OpacityArray = [None, '']"
WRITE(LU_PARAVIEW,'(A)') "    stlDisplay.OpacityTransferFunction = piecewisefunction"
WRITE(LU_PARAVIEW,'(A)') "    stlDisplay.DataAxesGrid = gridaxesrep"
WRITE(LU_PARAVIEW,'(A)') "    stlDisplay.PolarAxes = polaraxesrep"
WRITE(LU_PARAVIEW,'(A)') "    stlDisplay.SelectInputVectors = [None, '']"
WRITE(LU_PARAVIEW,'(A)') "    stlDisplay.WriteLog = ''"
WRITE(LU_PARAVIEW,'(A)') "# Load data files"
WRITE(LU_PARAVIEW,'(A)') "sm3dFiles = [indir+sep+rdir+sep+chid+'_SM3D.vtkhdf']"
WRITE(LU_PARAVIEW,'(A)') "if os.path.exists(sm3dFiles[0]) is False: sm3dFiles = []"
WRITE(LU_PARAVIEW,'(A,A)') "sl2dxFiles = [indir+sep+rdir+sep+x for x in fileList ",&
                            "if ('_X_' in x) and ('.vtkhdf' in x)]"
WRITE(LU_PARAVIEW,'(A,A)') "sl2dyFiles = [indir+sep+rdir+sep+x for x in fileList ",&
                            "if ('_Y_' in x) and ('.vtkhdf' in x)]"
WRITE(LU_PARAVIEW,'(A,A)') "sl2dzFiles = [indir+sep+rdir+sep+x for x in fileList ",&
                            "if ('_Z_' in x) and ('.vtkhdf' in x)]"
WRITE(LU_PARAVIEW,'(A,A)') "sl2daFiles = [indir+sep+rdir+sep+x for x in fileList ",&
                            "if ('_AGL_' in x) and ('.vtkhdf' in x)]"
WRITE(LU_PARAVIEW,'(A,A)') "sl3dFiles = [indir+sep+rdir+sep+x for x in fileList ",&
                            "if ('_SL3D_' in x) and ('.vtkhdf' in x)]"
WRITE(LU_PARAVIEW,'(A)') "bndfFiles = [indir+sep+rdir+sep+chid+'_BNDF.vtkhdf']"
WRITE(LU_PARAVIEW,'(A,A)') "partFiles = [indir+sep+rdir+sep+x for x in fileList ",&
                               "if ('_PART_' in x) and ('.vtkhdf' in x)]"

WRITE(LU_PARAVIEW,'(A)') "# Add boundary data"
WRITE(LU_PARAVIEW,'(A)') "if len(bndfFiles) > 0:"
WRITE(LU_PARAVIEW,'(A)') "    if remoteConnection:"
WRITE(LU_PARAVIEW,'(A,A)') "        BoundaryData = VTKHDFReader(",&
                                        "registrationName='Boundary', FileName=bndfFiles)"
WRITE(LU_PARAVIEW,'(A)') "    else:"
WRITE(LU_PARAVIEW,'(A,A)') "        BoundaryData = VTKHDFReader(",&
                                        "registrationName='Boundary', FileName=bndfFiles)"
WRITE(LU_PARAVIEW,'(A)') "# Add smoke 3d data"
WRITE(LU_PARAVIEW,'(A)') "if len(sm3dFiles) > 0:"
WRITE(LU_PARAVIEW,'(A)') "    if remoteConnection:"
WRITE(LU_PARAVIEW,'(A,A)') "        sm3dData = VTKHDFReader(",&
                                     "registrationName='Raw Smoke 3D', FileName=sm3dFiles)"
WRITE(LU_PARAVIEW,'(A)') "    else:"
WRITE(LU_PARAVIEW,'(A,A)') "        sm3dData = VTKHDFReader(",&
                                     "registrationName='Raw Smoke 3D', FileName=sm3dFiles)"
WRITE(LU_PARAVIEW,'(A)') "    smokeName = None"
WRITE(LU_PARAVIEW,'(A)') "    fireName = None"
WRITE(LU_PARAVIEW,'(A)') "    for s in sm3dData.PointArrayStatus:"
WRITE(LU_PARAVIEW,'(A)') "        if ('smoke' in s.lower() or 'soot' in s.lower()):"
WRITE(LU_PARAVIEW,'(A)') "            smokeName = s"
WRITE(LU_PARAVIEW,'(A)') "        if ('hrrpuv' in s.lower()):"
WRITE(LU_PARAVIEW,'(A)') "            fireName = s"
WRITE(LU_PARAVIEW,'(A)') "# Add 3d slice data"
WRITE(LU_PARAVIEW,'(A)') "if len(sl3dFiles) > 0:"
WRITE(LU_PARAVIEW,'(A)') "    if remoteConnection:"
WRITE(LU_PARAVIEW,'(A,A)') "        sl3dData = VTKHDFReader(",&
                                        "registrationName='Raw 3D Slice', FileName=sl3dFiles)"
WRITE(LU_PARAVIEW,'(A)') "    else:"
WRITE(LU_PARAVIEW,'(A,A)') "        sl3dData = VTKHDFReader(",&
                                     "registrationName='Raw 3D Slice', FileName=sl3dFiles)"
WRITE(LU_PARAVIEW,'(A,A)') "    sl3dImage = ResampleToImage(",&
                                    "registrationName='Sampled 3D Slice', Input=sl3dData)"
WRITE(LU_PARAVIEW,'(A,A)') "    sl3dSlice = Slice(",&
                                    "registrationName='3D Slice Extraction', Input=sl3dImage)"
WRITE(LU_PARAVIEW,'(A)') "    sl3dSlice.SliceType = 'Plane'"
WRITE(LU_PARAVIEW,'(A)') "    sl3dSlice.HyperTreeGridSlicer = 'Plane'"
WRITE(LU_PARAVIEW,'(A)') "    sl3dSlice.SliceOffsetValues = [0.0]"
WRITE(LU_PARAVIEW,'(A)') "    sl3dSlice.SliceType.Origin = CenterOfRotation"
WRITE(LU_PARAVIEW,'(A)') "    sl3dSlice.HyperTreeGridSlicer.Origin = CenterOfRotation"

WRITE(LU_PARAVIEW,'(A)') "# Add 2d slice data"
WRITE(LU_PARAVIEW,'(A,A)') "for sl2dFiles, axis_name in zip([sl2dxFiles,sl2dyFiles,sl2dzFiles,sl2daFiles],",&
                           "    ['X','Y','Z','AGL']):"
WRITE(LU_PARAVIEW,'(A)') "    if len(sl2dFiles) > 0:"
WRITE(LU_PARAVIEW,'(A,A)') "        slcfTypes = slcfTypes = [x.split(chid+'_'+axis_name+'_')[1]",&
                                  ".replace('.vtkhdf','') for x in sl2dFiles]"
WRITE(LU_PARAVIEW,'(A)') "        slcfTypes = [x.replace('neg_','-').replace('pos_','') for x in slcfTypes]"
WRITE(LU_PARAVIEW,'(A)') "        uniqueSlcfTypes = sorted(list(set(slcfTypes)))"
WRITE(LU_PARAVIEW,'(A)') "        for slcfType in uniqueSlcfTypes:"
WRITE(LU_PARAVIEW,'(A)') "            axis=float(slcfType)/100"
WRITE(LU_PARAVIEW,'(A)') "            if remoteConnection:"
WRITE(LU_PARAVIEW,'(A,A)') "                slcf_files = sorted([x for x,y in zip(sl2dFiles, slcfTypes)",&
                                                "if y == slcfType])"
WRITE(LU_PARAVIEW,'(A,A)') "                sl2dData = VTKHDFReader(",&
                                                "registrationName='%s=%0.4f'%(axis_name,axis), FileName=slcf_files)"
WRITE(LU_PARAVIEW,'(A)') "            else:"
WRITE(LU_PARAVIEW,'(A,A)') "                slcf_files = sorted([indir+sep+rdir + x.split(sep)[-1] for x,y in ",&
                                                "zip(sl2dFiles, slcfTypes) if y == slcfType])"
WRITE(LU_PARAVIEW,'(A,A)') "                sl2dData = VTKHDFReader(",&
                                                "registrationName='%s=%0.4f'%(axis_name,axis), FileName=slcf_files)"
WRITE(LU_PARAVIEW,'(A)') "# Add particle data"
! Every particle of a class is drawn in the class's colour, which is not stored per point,
! so name the colours here.  Each particle file also carries its class's colour in the
! COLOR attribute of its VTKHDF group.

WRITE(LU_PARAVIEW,'(A)') "partColors = {}"
DO N=1,N_LAGRANGIAN_CLASSES
   RGB_PART = GET_PART_CLASS_COLOR(N)
   WRITE(LU_PARAVIEW,'(A,A,A,F6.3,A,F6.3,A,F6.3,A)') "partColors['",TRIM(LAGRANGIAN_PARTICLE_CLASS(N)%ID),&
      "'] = [",RGB_PART(1),", ",RGB_PART(2),", ",RGB_PART(3),"]"
ENDDO

WRITE(LU_PARAVIEW,'(A)') "if len(partFiles) > 0:"
WRITE(LU_PARAVIEW,'(A)') "    for partFile in partFiles:"
WRITE(LU_PARAVIEW,'(A)') "        partType = partFile.split('_PART_')[1].rsplit('.vtkhdf', 1)[0]"
WRITE(LU_PARAVIEW,'(A,A)') "        partData = VTKHDFReader(",&
                                        "registrationName='Particle: '+partType, FileName=[partFile])"
WRITE(LU_PARAVIEW,'(A)') "        partDisplay = Show(partData, renderView1, 'GeometryRepresentation')"
WRITE(LU_PARAVIEW,'(A)') "        partDisplay.Representation = 'Point Gaussian'"
WRITE(LU_PARAVIEW,'(A)') "        partDisplay.ColorArrayName = [None, '']"
WRITE(LU_PARAVIEW,'(A)') "        partRGB = partColors.get(partType, [0.7, 0.7, 0.7])"
WRITE(LU_PARAVIEW,'(A)') "        partDisplay.AmbientColor = partRGB"
WRITE(LU_PARAVIEW,'(A)') "        partDisplay.DiffuseColor = partRGB"
WRITE(LU_PARAVIEW,'(A)') "        partDisplay.GaussianRadius = 0.05"
WRITE(LU_PARAVIEW,'(A)') "        partDisplay.ShaderPreset = 'Plain circle'"

WRITE(LU_PARAVIEW,'(A)') "if len(sm3dFiles) > 0:"
WRITE(LU_PARAVIEW,'(A)') "    # ----------------------------------------------------------------"
WRITE(LU_PARAVIEW,'(A)') "    # setup filter for fire 3d data"
WRITE(LU_PARAVIEW,'(A)') "    # ----------------------------------------------------------------"
WRITE(LU_PARAVIEW,'(A)') "    if fireName is not None:"
WRITE(LU_PARAVIEW,'(A)') "        fireImage = ResampleToImage(registrationName='Fire', Input=sm3dData)"
WRITE(LU_PARAVIEW,'(A)') "        fireImageDisplay = Show(fireImage, renderView1, 'UniformGridRepresentation')"
WRITE(LU_PARAVIEW,'(A)') "        # get 2D transfer function for 'HRRPUV'"
WRITE(LU_PARAVIEW,'(A)') "        hRRPUVTF2D = GetTransferFunction2D(fireName, separate=True)"
WRITE(LU_PARAVIEW,'(A)') "        # get color transfer function/color map for 'HRRPUV'"
WRITE(LU_PARAVIEW,'(A)') "        hRRPUVLUT = GetColorTransferFunction(fireName, separate=True)"
WRITE(LU_PARAVIEW,'(A)') "        hRRPUVLUT.TransferFunction2D = hRRPUVTF2D"
WRITE(LU_PARAVIEW,'(A,A)') "        hRRPUVLUT.RGBPoints = [0.0, 0.0, 0.0, 0.0, 25.4, 0.9, 0.0, 0.0, 76.2, ",&
                                  "0.9, 0.9, 0.0, 254.0, 1.0, 1.0, 1.0]"
WRITE(LU_PARAVIEW,'(A)') "        hRRPUVLUT.ColorSpace = 'RGB'"
WRITE(LU_PARAVIEW,'(A)') "        hRRPUVLUT.NanColor = [0.0, 0.5, 1.0]"
WRITE(LU_PARAVIEW,'(A)') "        hRRPUVLUT.ScalarRangeInitialized = 1.0"
WRITE(LU_PARAVIEW,'(A)') "        # get opacity transfer function/opacity map for 'HRRPUV'"
WRITE(LU_PARAVIEW,'(A)') "        hRRPUVPWF = GetOpacityTransferFunction(fireName, separate=True)"
WRITE(LU_PARAVIEW,'(A)') "        hRRPUVPWF.Points = [0.0, 0.0, 0.5, 0.0, 254.0, 1.0, 0.5, 0.0]"
WRITE(LU_PARAVIEW,'(A)') "        hRRPUVPWF.ScalarRangeInitialized = 1"
WRITE(LU_PARAVIEW,'(A)') "        # trace defaults for the display properties."
WRITE(LU_PARAVIEW,'(A)') "        fireImageDisplay.Representation = 'Volume'"
WRITE(LU_PARAVIEW,'(A)') "        fireImageDisplay.ColorArrayName = ['POINTS', fireName]"
WRITE(LU_PARAVIEW,'(A)') "        fireImageDisplay.LookupTable = hRRPUVLUT"
WRITE(LU_PARAVIEW,'(A)') "        fireImageDisplay.SelectTCoordArray = 'None'"
WRITE(LU_PARAVIEW,'(A)') "        fireImageDisplay.SelectNormalArray = 'None'"
WRITE(LU_PARAVIEW,'(A)') "        fireImageDisplay.SelectTangentArray = 'None'"
WRITE(LU_PARAVIEW,'(A)') "        fireImageDisplay.OSPRayScaleArray = fireName"
WRITE(LU_PARAVIEW,'(A)') "        fireImageDisplay.OSPRayScaleFunction = piecewisefunction"
WRITE(LU_PARAVIEW,'(A)') "        fireImageDisplay.SelectOrientationVectors = 'None'"
WRITE(LU_PARAVIEW,'(A)') "        fireImageDisplay.ScaleFactor = 3.0"
WRITE(LU_PARAVIEW,'(A)') "        fireImageDisplay.SelectScaleArray = fireName"
WRITE(LU_PARAVIEW,'(A)') "        fireImageDisplay.GlyphType = 'Arrow'"
WRITE(LU_PARAVIEW,'(A)') "        fireImageDisplay.GlyphTableIndexArray = fireName"
WRITE(LU_PARAVIEW,'(A)') "        fireImageDisplay.GaussianRadius = 0.15"
WRITE(LU_PARAVIEW,'(A)') "        fireImageDisplay.SetScaleArray = ['POINTS', fireName]"
WRITE(LU_PARAVIEW,'(A)') "        fireImageDisplay.ScaleTransferFunction = piecewisefunction"
WRITE(LU_PARAVIEW,'(A)') "        fireImageDisplay.OpacityArray = ['POINTS', fireName]"
WRITE(LU_PARAVIEW,'(A)') "        fireImageDisplay.OpacityTransferFunction = piecewisefunction"
WRITE(LU_PARAVIEW,'(A)') "        fireImageDisplay.DataAxesGrid = gridaxesrep"
WRITE(LU_PARAVIEW,'(A)') "        fireImageDisplay.PolarAxes = polaraxesrep"
WRITE(LU_PARAVIEW,'(A,F15.5)') "        fireImageDisplay.ScalarOpacityUnitDistance = ",CAM_R/18._EB
WRITE(LU_PARAVIEW,'(A)') "        fireImageDisplay.ScalarOpacityFunction = hRRPUVPWF"
WRITE(LU_PARAVIEW,'(A)') "        fireImageDisplay.TransferFunction2D = hRRPUVTF2D"
WRITE(LU_PARAVIEW,'(A)') "        fireImageDisplay.OpacityArrayName = ['POINTS', fireName]"
WRITE(LU_PARAVIEW,'(A)') "        fireImageDisplay.ColorArray2Name = ['POINTS', fireName]"
WRITE(LU_PARAVIEW,'(A)') "        fireImageDisplay.SliceFunction = 'Plane'"
WRITE(LU_PARAVIEW,'(A)') "        fireImageDisplay.Slice = 49"
WRITE(LU_PARAVIEW,'(A)') "        fireImageDisplay.SelectInputVectors = ['POINTS', '']"
WRITE(LU_PARAVIEW,'(A)') "        fireImageDisplay.WriteLog = ''"
WRITE(LU_PARAVIEW,'(A)') "        # init the piecewisefunction selected for 'ScaleTransferFunction'"
WRITE(LU_PARAVIEW,'(A,A)') "        fireImageDisplay.ScaleTransferFunction.Points = [0.0, 0.0, 0.5, 0.0, 0.0, ",&
                                  "1.0, 0.5, 0.0]"
WRITE(LU_PARAVIEW,'(A)') "        # init the piecewisefunction selected for 'OpacityTransferFunction'"
WRITE(LU_PARAVIEW,'(A,A)') "        fireImageDisplay.OpacityTransferFunction.Points = [0.0, 0.0, 0.5, 0.0, 0.0, ",&
                                  "1.0, 0.5, 0.0]"
WRITE(LU_PARAVIEW,'(A)') "        # init the 'Plane' selected for 'SliceFunction'"
WRITE(LU_PARAVIEW,'(A)') "        fireImageDisplay.SliceFunction.Origin = CenterOfRotation"
WRITE(LU_PARAVIEW,'(A)') "        fireImageDisplay.UseSeparateColorMap = True"
WRITE(LU_PARAVIEW,'(A)') "    # ----------------------------------------------------------------"
WRITE(LU_PARAVIEW,'(A)') "    # setup filter for smoke 3d data"
WRITE(LU_PARAVIEW,'(A)') "    # ----------------------------------------------------------------"
WRITE(LU_PARAVIEW,'(A)') "    if smokeName is not None:"
WRITE(LU_PARAVIEW,'(A)') "        smokeImage = ResampleToImage(registrationName='Smoke', Input=sm3dData)"
WRITE(LU_PARAVIEW,'(A)') "        smokeImageDisplay = Show(smokeImage, renderView1, 'UniformGridRepresentation')"
WRITE(LU_PARAVIEW,'(A)') "        # get 2D transfer function for 'SOOTDENSITY'"
WRITE(LU_PARAVIEW,'(A)') "        sOOTDENSITYTF2D = GetTransferFunction2D(smokeName)"
WRITE(LU_PARAVIEW,'(A)') "        # get color transfer function/color map for 'SOOTDENSITY'"
WRITE(LU_PARAVIEW,'(A)') "        sOOTDENSITYLUT = GetColorTransferFunction(smokeName)"
WRITE(LU_PARAVIEW,'(A)') "        sOOTDENSITYLUT.TransferFunction2D = sOOTDENSITYTF2D"
WRITE(LU_PARAVIEW,'(A)') "        sOOTDENSITYLUT.RGBPoints = [0.0, 0.0, 0.0, 0.0, 254.0, 0.0, 0.0, 0.0]"
WRITE(LU_PARAVIEW,'(A)') "        sOOTDENSITYLUT.ColorSpace = 'RGB'"
WRITE(LU_PARAVIEW,'(A)') "        sOOTDENSITYLUT.NanColor = [1.0, 0.0, 0.0]"
WRITE(LU_PARAVIEW,'(A)') "        sOOTDENSITYLUT.ScalarRangeInitialized = 1.0"
WRITE(LU_PARAVIEW,'(A)') "        # get opacity transfer function/opacity map for 'SOOTDENSITY'"
WRITE(LU_PARAVIEW,'(A)') "        sOOTDENSITYPWF = GetOpacityTransferFunction(smokeName)"

! ParaView draws the fire and smoke as two volumes and cannot interleave their samples,
! so the smoke has to stay thin enough to see the flame through.  An opacity that reaches
! 0.25 at a scaled soot density of 1 out of 254 makes a third of a typical domain a quarter
! opaque and hides the flame inside it.  The unit distances scale with
! the domain, otherwise the same input renders differently at different physical sizes.

WRITE(LU_PARAVIEW,'(A)') "        sOOTDENSITYPWF.Points = [0.0, 0.0, 0.5, 0.0, 254.0, 0.3, 0.5, 0.0]"
WRITE(LU_PARAVIEW,'(A)') "        sOOTDENSITYPWF.ScalarRangeInitialized = 1"
WRITE(LU_PARAVIEW,'(A)') "        # trace defaults for the display properties."
WRITE(LU_PARAVIEW,'(A)') "        smokeImageDisplay.Representation = 'Volume'"
WRITE(LU_PARAVIEW,'(A)') "        smokeImageDisplay.ColorArrayName = ['POINTS', smokeName]"
WRITE(LU_PARAVIEW,'(A)') "        smokeImageDisplay.LookupTable = sOOTDENSITYLUT"
WRITE(LU_PARAVIEW,'(A)') "        smokeImageDisplay.SelectTCoordArray = 'None'"
WRITE(LU_PARAVIEW,'(A)') "        smokeImageDisplay.SelectNormalArray = 'None'"
WRITE(LU_PARAVIEW,'(A)') "        smokeImageDisplay.SelectTangentArray = 'None'"
WRITE(LU_PARAVIEW,'(A)') "        smokeImageDisplay.OSPRayScaleArray = smokeName"
WRITE(LU_PARAVIEW,'(A)') "        smokeImageDisplay.OSPRayScaleFunction = piecewisefunction"
WRITE(LU_PARAVIEW,'(A)') "        smokeImageDisplay.SelectOrientationVectors = 'None'"
WRITE(LU_PARAVIEW,'(A)') "        smokeImageDisplay.ScaleFactor = 3.0"
WRITE(LU_PARAVIEW,'(A)') "        smokeImageDisplay.SelectScaleArray = smokeName"
WRITE(LU_PARAVIEW,'(A)') "        smokeImageDisplay.GlyphType = 'Arrow'"
WRITE(LU_PARAVIEW,'(A)') "        smokeImageDisplay.GlyphTableIndexArray = smokeName"
WRITE(LU_PARAVIEW,'(A)') "        smokeImageDisplay.GaussianRadius = 0.15"
WRITE(LU_PARAVIEW,'(A)') "        smokeImageDisplay.SetScaleArray = ['POINTS', smokeName]"
WRITE(LU_PARAVIEW,'(A)') "        smokeImageDisplay.ScaleTransferFunction = piecewisefunction"
WRITE(LU_PARAVIEW,'(A)') "        smokeImageDisplay.OpacityArray = ['POINTS', smokeName]"
WRITE(LU_PARAVIEW,'(A)') "        smokeImageDisplay.OpacityTransferFunction = piecewisefunction"
WRITE(LU_PARAVIEW,'(A)') "        smokeImageDisplay.DataAxesGrid = gridaxesrep"
WRITE(LU_PARAVIEW,'(A)') "        smokeImageDisplay.PolarAxes = polaraxesrep"
WRITE(LU_PARAVIEW,'(A)') "        smokeImageDisplay.ScalarOpacityFunction = sOOTDENSITYPWF"
WRITE(LU_PARAVIEW,'(A,F15.5)') "        smokeImageDisplay.ScalarOpacityUnitDistance = ",CAM_R/6._EB
WRITE(LU_PARAVIEW,'(A)') "        smokeImageDisplay.OpacityArrayName = ['POINTS', smokeName]"
WRITE(LU_PARAVIEW,'(A)') "        smokeImageDisplay.SelectInputVectors = [None, '']"
WRITE(LU_PARAVIEW,'(A)') "        smokeImageDisplay.WriteLog = ''"
WRITE(LU_PARAVIEW,'(A)') "        # init the piecewisefunction selected for 'ScaleTransferFunction'"
WRITE(LU_PARAVIEW,'(A)') "        smokeImageDisplay.ScaleTransferFunction.Points =[0.0, 0.0, 0.5, 0.0, 1.0, 1.0, 0.5, 0.0]"
WRITE(LU_PARAVIEW,'(A)') "        # init the piecewisefunction selected for 'OpacityTransferFunction'"
WRITE(LU_PARAVIEW,'(A)') "        smokeImageDisplay.OpacityTransferFunction.Points =[0.0, 0.0, 0.5, 0.0, 1.0, 1.0, 0.5, 0.0]"

WRITE(LU_PARAVIEW,'(A)') "# ----------------------------------------------------------------"
WRITE(LU_PARAVIEW,'(A)') "# setup animation scene, tracks and keyframes"
WRITE(LU_PARAVIEW,'(A)') "# note: the Get..() functions create a new object, if needed"
WRITE(LU_PARAVIEW,'(A)') "# ----------------------------------------------------------------"

WRITE(LU_PARAVIEW,'(A)') "# get time animation track"
WRITE(LU_PARAVIEW,'(A)') "timeAnimationCue1 = GetTimeTrack()"

WRITE(LU_PARAVIEW,'(A)') "# initialize the animation scene"

WRITE(LU_PARAVIEW,'(A)') "# get the time-keeper"
WRITE(LU_PARAVIEW,'(A)') "timeKeeper1 = GetTimeKeeper()"
WRITE(LU_PARAVIEW,'(A)') "# initialize the timekeeper"
WRITE(LU_PARAVIEW,'(A)') "# initialize the animation track"
WRITE(LU_PARAVIEW,'(A)') "# get animation scene"
WRITE(LU_PARAVIEW,'(A)') "animationScene1 = GetAnimationScene()"

WRITE(LU_PARAVIEW,'(A)') "# initialize the animation scene"
WRITE(LU_PARAVIEW,'(A)') "animationScene1.ViewModules = renderView1"
WRITE(LU_PARAVIEW,'(A)') "animationScene1.Cues = timeAnimationCue1"
WRITE(LU_PARAVIEW,'(A)') "animationScene1.AnimationTime = T_Begin"
WRITE(LU_PARAVIEW,'(A)') "animationScene1.PlayMode = 'Snap To TimeSteps'"

WRITE(LU_PARAVIEW,'(A)') "# ----------------------------------------------------------------"
WRITE(LU_PARAVIEW,'(A)') "# restore active source"
WRITE(LU_PARAVIEW,'(A)') "if len(sm3dFiles) > 0:"
WRITE(LU_PARAVIEW,'(A)') "    SetActiveSource(sm3dData)"
WRITE(LU_PARAVIEW,'(A)') "# ----------------------------------------------------------------"

CLOSE(LU_PARAVIEW)

T_USED(7) = T_USED(7) + CURRENT_TIME() - TNOW

END SUBROUTINE WRITE_PARAVIEW_STATE_FILE


#ifdef WITH_HDF5

!------------------------------------------------------------------------------
! VTKHDF output drivers.  They live here so that all HDF5-specific output code is in one
! module.
!------------------------------------------------------------------------------

!> \brief Write the VTKHDF mesh outputs that are due at the current time
!>
!> \param T Current simulation time (s)
!> \param DT Current time step size (s)
!> \param INITIAL_DUMP True on the first call, which creates the files

SUBROUTINE DUMP_VTK_MESH_OUTPUTS_SERIES(T,DT,INITIAL_DUMP)

USE COMP_FUNCTIONS, ONLY : CURRENT_TIME
REAL(EB), INTENT(IN) :: T,DT
LOGICAL, INTENT(IN) :: INITIAL_DUMP
REAL(EB) :: TNOW
LOGICAL :: DO_SL3D,DO_SLCF,DO_SM3D,DO_BNDF,DO_PART
INTEGER :: NM

TNOW = CURRENT_TIME()

IF (INITIAL_DUMP) THEN
   CALL INITIALIZE_SMOKE3D_VTKHDF_SERIES()
   CALL INITIALIZE_SLCF_VTKHDF_SERIES()
   CALL INITIALIZE_BNDF_VTKHDF_SERIES()
   CALL INITIALIZE_VTKHDF_PART()
ENDIF

CALL VTK_OUTPUT_DUE(SL3D_VTK_CLOCK,SL3D_VTK_COUNTER,T,.TRUE.,DO_SL3D)
CALL VTK_OUTPUT_DUE(SLCF_VTK_CLOCK,SLCF_VTK_COUNTER,T,.TRUE.,DO_SLCF)
CALL VTK_OUTPUT_DUE(SM3D_VTK_CLOCK,SM3D_VTK_COUNTER,T,.TRUE.,DO_SM3D)
CALL VTK_OUTPUT_DUE(BNDF_VTK_CLOCK,BNDF_VTK_COUNTER,T,.FALSE.,DO_BNDF)
CALL VTK_OUTPUT_DUE(PART_VTK_CLOCK,PART_VTK_COUNTER,T,.FALSE.,DO_PART)
DO_SM3D = DO_SM3D .AND. N_SMOKE3D>0

! The 3-D and planar slices share a writer, so the work they have in common is done once when
! both are due.

IF (DO_SL3D .OR. DO_SLCF) CALL DUMP_SLCF_VTK(T,DT,DO_SL3D,DO_SLCF)
IF (DO_SM3D) CALL DUMP_SMOKE3D_VTKHDF(T,DT)
IF (DO_BNDF) CALL DUMP_BNDF_VTKHDF(T,DT)
IF (DO_PART) CALL DUMP_PART_VTKHDF(T)

! Note the files written, for FLUSH_VTKHDF to write out at the next flush time

SLCF_UNFLUSHED = SLCF_UNFLUSHED .OR. INITIAL_DUMP .OR. DO_SL3D .OR. DO_SLCF
SM3D_UNFLUSHED = SM3D_UNFLUSHED .OR. INITIAL_DUMP .OR. DO_SM3D
BNDF_UNFLUSHED = BNDF_UNFLUSHED .OR. INITIAL_DUMP .OR. DO_BNDF
PART_UNFLUSHED = PART_UNFLUSHED .OR. INITIAL_DUMP .OR. DO_PART

! Spreadsheet data is written here only when the Smokeview path is switched off.
! When WRITE_SMV is true, DUMP_MESH_OUTPUTS writes it instead.

IF (.NOT.WRITE_SMV) THEN
   DO NM=LOWER_MESH_INDEX,UPPER_MESH_INDEX
      CALL DUMP_MESH_SPREADSHEET_OUTPUTS(T,NM)
   ENDDO
ENDIF

T_USED(7) = T_USED(7) + CURRENT_TIME() - TNOW

END SUBROUTINE DUMP_VTK_MESH_OUTPUTS_SERIES


!> \brief Decide whether an output is due and, if it is, move its clock past the current time
!>
!> \param CLOCK Output times
!> \param COUNTER Index into CLOCK of the next output time, by mesh; LOWER_MESH_INDEX's is used
!> \param T Current simulation time (s)
!> \param AT_INSTABILITY Also write the output when the run is stopping on a numerical instability
!> \param DUE True if the output is to be written now (out)

SUBROUTINE VTK_OUTPUT_DUE(CLOCK,COUNTER,T,AT_INSTABILITY,DUE)
REAL(EB), ALLOCATABLE, DIMENSION(:), INTENT(IN) :: CLOCK
INTEGER, ALLOCATABLE, DIMENSION(:), INTENT(INOUT) :: COUNTER
REAL(EB), INTENT(IN) :: T
LOGICAL, INTENT(IN) :: AT_INSTABILITY
LOGICAL, INTENT(OUT) :: DUE
DUE = T>=CLOCK(COUNTER(LOWER_MESH_INDEX))-TWENTY_EPSILON_EB .OR. (AT_INSTABILITY .AND. STOP_STATUS==INSTABILITY_STOP)
IF (.NOT.DUE) RETURN
DO WHILE (COUNTER(LOWER_MESH_INDEX)<SIZE(CLOCK)-1)
   COUNTER(LOWER_MESH_INDEX) = COUNTER(LOWER_MESH_INDEX) + 1
   IF (CLOCK(COUNTER(LOWER_MESH_INDEX))>=T) EXIT
ENDDO
END SUBROUTINE VTK_OUTPUT_DUE


!> \brief Chunk length for a dataset that grows by the same blocks at every output time
!>
!> \param COUNTS Length of the block each part adds at every output time
!>
!> A compressed chunk that straddles two output times, or two processes' blocks, has to be read
!> back, merged and compressed again when its second half arrives.  So the chunk is one block
!> when every non-empty block has the same length and that length is not too small, as for
!> uniform meshes, and is otherwise a whole output time.

INTEGER FUNCTION VTK_STEP_CHUNK(COUNTS)
INTEGER, DIMENSION(:), INTENT(IN) :: COUNTS
INTEGER(HSIZE_T) :: NMAX,NMIN,NSUM
NMAX = INT(MAXVAL(COUNTS),HSIZE_T)
NMIN = INT(MINVAL(COUNTS,MASK=COUNTS>0),HSIZE_T)
NSUM = SUM(INT(COUNTS,HSIZE_T))
IF (NMIN==NMAX .AND. NMAX>=VTK_CHUNK_MIN) THEN
   VTK_STEP_CHUNK = INT(MIN(NMAX,VTK_CHUNK_MAX))
ELSE
   VTK_STEP_CHUNK = INT(MAX(1_HSIZE_T,MIN(NSUM,VTK_CHUNK_MAX)))
ENDIF
END FUNCTION VTK_STEP_CHUNK


!> \brief Dump Lagrangian particle data to CHID.prt5
!>
!> \param T Current simulation time (s)

SUBROUTINE INITIALIZE_SMOKE3D_VTKHDF_SERIES()

! Only generate file if at least one SMOKE3D quantity requested
IF (N_SMOKE3D > 0) CALL INITIALIZE_VTKHDF_SMOKE3D()

END SUBROUTINE INITIALIZE_SMOKE3D_VTKHDF_SERIES

!> \brief Set up the boundary VTKHDF output for the run

SUBROUTINE INITIALIZE_BNDF_VTKHDF_SERIES()

CHARACTER(FN_LENGTH) :: FILENAME

WRITE(FILENAME,'(A,A,A)') "",TRIM(VTK_DIR)//TRIM(CHID),'_BNDF.vtkhdf'
CALL INITIALIZE_VTKHDF_BNDF(FILENAME)

END SUBROUTINE INITIALIZE_BNDF_VTKHDF_SERIES


!> \brief Set up the slice VTKHDF output for the run, one file per unique slice plane

SUBROUTINE INITIALIZE_SLCF_VTKHDF_SERIES()

CHARACTER(FN_LENGTH) :: FILENAME,SLCFNAME
INTEGER :: IQ

ALLOCATE(HDF_SLCF_FILE_ID(MESHES(1)%N_UNIQUE_SLCF))
ALLOCATE(HDF_SLCF_PLIST_ID(MESHES(1)%N_UNIQUE_SLCF))
ALLOCATE(HDF_SLCF_CRP_LIST(MESHES(1)%N_UNIQUE_SLCF))
ALLOCATE(HDF_SLCF_G1(MESHES(1)%N_UNIQUE_SLCF))
ALLOCATE(HDF_SLCF_G2(MESHES(1)%N_UNIQUE_SLCF))
ALLOCATE(HDF_SLCF_G3(MESHES(1)%N_UNIQUE_SLCF))
ALLOCATE(HDF_SLCF_G4(MESHES(1)%N_UNIQUE_SLCF))
ALLOCATE(HDF_SLCF_G5(MESHES(1)%N_UNIQUE_SLCF))
ALLOCATE(HDF_SLCF_G6(MESHES(1)%N_UNIQUE_SLCF))
ALLOCATE(HDF_SLCF_G7(MESHES(1)%N_UNIQUE_SLCF))
ALLOCATE(HDF_SLCF_COUNTER(MESHES(1)%N_UNIQUE_SLCF))
ALLOCATE(HDF_SLCF_COMM(MESHES(1)%N_UNIQUE_SLCF))
ALLOCATE(HDF_SLCF_IN(MESHES(1)%N_UNIQUE_SLCF))
ALLOCATE(HDF_SLCF_LEAD(MESHES(1)%N_UNIQUE_SLCF))
ALLOCATE(HDF_SLCF_G1_NCELLS(MESHES(1)%N_UNIQUE_SLCF,NMESHES))
ALLOCATE(HDF_SLCF_G1_NPOINTS(MESHES(1)%N_UNIQUE_SLCF,NMESHES))
HDF_SLCF_G1_NCELLS = 0_IB32
HDF_SLCF_G1_NPOINTS = 0_IB32
UNIQUE_LOOPF: DO IQ=1,MESHES(1)%N_UNIQUE_SLCF
   SLCFNAME = MESHES(1)%UNIQUE_SLICE_NAMES(IQ)
   WRITE(FILENAME,'(A,A,A,A)') TRIM(VTK_DIR)//TRIM(CHID),'_',&
      TRIM(SLCFNAME),'.vtkhdf'
   CALL INITIALIZE_VTKHDF_SLICE(FILENAME,SLCFNAME,IQ)
   HDF_SLCF_COUNTER(IQ)=0
ENDDO UNIQUE_LOOPF

END SUBROUTINE INITIALIZE_SLCF_VTKHDF_SERIES


!> \brief Append one output time of Smoke3D data to the VTKHDF file
!>
!> \param T Current simulation time (s)
!> \param DT Current time step size (s)
!>
!> The values are scaled to bytes the way Smokeview's .s3d files scale them.

SUBROUTINE DUMP_SMOKE3D_VTKHDF(T,DT)

REAL(EB), INTENT(IN) :: T,DT
INTEGER :: NM,N,I,J,K,IP,MODE,N_TOTAL,N_LOCAL,N_LOCAL_TOT
INTEGER(HSIZE_T) :: BASE
INTEGER, DIMENSION(NMESHES) :: NPOINTS,BLOCK_START
INTEGER, DIMENSION(UPPER_MESH_INDEX-LOWER_MESH_INDEX+1) :: BLK_START,BLK_COUNT
INTEGER(IB8), ALLOCATABLE, DIMENSION(:) :: QQ_PACK_INT
REAL(EB), POINTER, DIMENSION(:,:,:) :: FF
REAL(FB) :: FACTOR,TEMP_MIN
TYPE(SMOKE3D_TYPE), POINTER :: S3

IF (N_SMOKE3D==0) RETURN
DRY = .FALSE.

CALL APPEND_STEP(HDF_SM3D_G5,HDF_SM3D_CRP_LIST,HDF_SM3D_PLIST_ID,HDF_SM3D_COUNTER,T,NMESHES,0_HSIZE_T,0_HSIZE_T)

N_TOTAL = 0
DO NM=1,NMESHES
   NPOINTS(NM) = HDF_SM3D_NPOINTS(NM)
   BLOCK_START(NM) = N_TOTAL
   N_TOTAL = N_TOTAL + NPOINTS(NM)
ENDDO
ALLOCATE(QQ_PACK_INT(MAX(1,SUM(NPOINTS(LOWER_MESH_INDEX:UPPER_MESH_INDEX)))))
TEMP_MIN = REAL(TMPA-TMPM,FB)

DATA_FILE_LOOP: DO N=1,N_SMOKE3D

   S3 => SMOKE3D_FILE(N)
   IF (S3%QUANTITY_INDEX==0) CYCLE DATA_FILE_LOOP
   SELECT CASE(S3%DISPLAY_TYPE)
      CASE('GAS')         ; MODE = 1
      CASE('FIRE')        ; MODE = 2
      CASE('TEMPERATURE') ; MODE = 3
      CASE DEFAULT        ; MODE = 0
   END SELECT

   N_LOCAL = 0
   N_LOCAL_TOT = 0
   MESH_LOOP: DO NM=LOWER_MESH_INDEX,UPPER_MESH_INDEX
      CALL POINT_TO_MESH(NM)
      FF => WORK3
      CALL GET_SMOKE3D_QQ(S3,T,DT,NM,FF,QQ)
      FACTOR = -REAL(S3%MASS_EXTINCTION_COEFFICIENT,FB)*REAL(DX(1),FB)
      IP = N_LOCAL_TOT
      DO K=0,KBAR
         DO J=0,JBAR
            DO I=0,IBAR
               IP = IP + 1
               QQ_PACK_INT(IP) = SMOKE3D_BYTE(REAL(QQ(I,J,K,1),FB))
            ENDDO
         ENDDO
      ENDDO
      N_LOCAL = N_LOCAL + 1
      BLK_START(N_LOCAL) = BLOCK_START(NM)
      BLK_COUNT(N_LOCAL) = NPOINTS(NM)
      N_LOCAL_TOT = N_LOCAL_TOT + NPOINTS(NM)
   ENDDO MESH_LOOP

   CALL APPEND_BLOCKS(HDF_SM3D_G4,TRIM(S3%SMOKEVIEW_LABEL(1:30)),VTK_STEP_CHUNK(NPOINTS),N_TOTAL,N_LOCAL,&
                      BLK_START,BLK_COUNT,HDF_SM3D_CRP_LIST,HDF_SM3D_PLIST_ID,BASE,BDATA=QQ_PACK_INT)
   CALL APPEND_STEP_INDEX(HDF_SM3D_G7,TRIM(S3%SMOKEVIEW_LABEL(1:30)),BASE,HDF_SM3D_CRP_LIST,HDF_SM3D_PLIST_ID)

ENDDO DATA_FILE_LOOP

DEALLOCATE(QQ_PACK_INT)

CONTAINS

!> \brief Scale one Smoke3D value to the byte Smokeview expects
!>
!> \param V Value of the quantity at a grid node

INTEGER(IB8) FUNCTION SMOKE3D_BYTE(V)
REAL(FB), INTENT(IN) :: V
REAL(FB) :: VAL_SMV
SELECT CASE(MODE)
   CASE(1) ; VAL_SMV = 254*(1.0_FB-EXP(FACTOR*MAX(0.0_FB,V)))
   CASE(2) ; VAL_SMV = 254*(MIN(HRRPUV_MAX_SMV,MAX(0._FB,V))/HRRPUV_MAX_SMV)
   CASE(3) ; VAL_SMV = 254*((MIN(TEMP_MAX_SMV,MAX(TEMP_MIN,V))-TEMP_MIN)/(TEMP_MAX_SMV-TEMP_MIN))
   CASE DEFAULT ; VAL_SMV = V
END SELECT
SMOKE3D_BYTE = INT(NINT(VAL_SMV),IB8)
END FUNCTION SMOKE3D_BYTE

END SUBROUTINE DUMP_SMOKE3D_VTKHDF


!> \brief Map each requested slice to its file and to its index on each mesh of this process
!>
!> VTK_SLICE_PLANE(II) is the unique slice plane, and so the file, that entry II of the list of
!> every requested slice is written to.  It is 0 when an earlier entry already writes the same
!> quantity on the same plane.  VTK_SLICE_INDEX(II,NM) is the index of the slice in
!> MESHES(NM)%SLICE, or 0 when the slice misses mesh NM.

SUBROUTINE BUILD_VTK_SLICE_MAPS

INTEGER :: II,JJ,IQ,NM,N
TYPE (MESH_TYPE), POINTER :: M

ALLOCATE(VTK_SLICE_PLANE(MESHES(1)%N_SLCF_VTK))
ALLOCATE(VTK_SLICE_INDEX(MESHES(1)%N_SLCF_VTK,LOWER_MESH_INDEX:UPPER_MESH_INDEX))
VTK_SLICE_PLANE = 0
VTK_SLICE_INDEX = 0

ALL_SLICE_LOOP: DO II=1,MESHES(1)%N_SLCF_VTK
   DO JJ=1,II-1
      IF (TRIM(MESHES(1)%ALL_SLICE_NAMES(JJ))==TRIM(MESHES(1)%ALL_SLICE_NAMES(II)) .AND. &
          TRIM(MESHES(1)%ALL_SLICE_QUANTITIES(JJ))==TRIM(MESHES(1)%ALL_SLICE_QUANTITIES(II))) CYCLE ALL_SLICE_LOOP
   ENDDO
   DO IQ=1,MESHES(1)%N_UNIQUE_SLCF
      IF (TRIM(MESHES(1)%UNIQUE_SLICE_NAMES(IQ))/=TRIM(MESHES(1)%ALL_SLICE_NAMES(II))) CYCLE
      VTK_SLICE_PLANE(II) = IQ
      EXIT
   ENDDO
   IF (VTK_SLICE_PLANE(II)==0) CYCLE ALL_SLICE_LOOP
   MESH_LOOP: DO NM=LOWER_MESH_INDEX,UPPER_MESH_INDEX
      M => MESHES(NM)
      IF (M%EMPTY_UNIQUE_SLICE(VTK_SLICE_PLANE(II))) CYCLE MESH_LOOP
      DO N=1,M%N_SLCF
         IF (TRIM(M%SLICE(N)%SLCF_NAME)/=TRIM(MESHES(1)%ALL_SLICE_NAMES(II))) CYCLE
         IF (TRIM(M%SLICE(N)%SMOKEVIEW_LABEL)/=TRIM(MESHES(1)%ALL_SLICE_QUANTITIES(II))) CYCLE
         VTK_SLICE_INDEX(II,NM) = N
         EXIT
      ENDDO
   ENDDO MESH_LOOP
ENDDO ALL_SLICE_LOOP

END SUBROUTINE BUILD_VTK_SLICE_MAPS


!> \brief Append one output time of slice data to the slice VTKHDF files
!>
!> \param T Current simulation time (s)
!> \param DT Current time step size (s)
!> \param DO_SL3D Write the 3-D slices
!> \param DO_SLCF Write the planar slices
!>
!> Each unique slice plane has a file of its own, holding every quantity requested on the plane,
!> and written only by the processes with points on the plane.  The quantities are evaluated
!> with the routines DUMP_SLCF uses, so the two outputs agree.

SUBROUTINE DUMP_SLCF_VTK(T,DT,DO_SL3D,DO_SLCF)

REAL(EB), INTENT(IN) :: T,DT
LOGICAL, INTENT(IN) :: DO_SL3D,DO_SLCF
INTEGER :: NM,IQ,II,N,SLICEIND,NTSL,I,J,K,IP,NX,NY,NP,N_TOTAL,N_LOCAL,N_LOCAL_TOT
INTEGER(HSIZE_T) :: BASE
INTEGER, DIMENSION(NMESHES) :: BLOCK_START
INTEGER, DIMENSION(UPPER_MESH_INDEX-LOWER_MESH_INDEX+1) :: BLK_START,BLK_COUNT
LOGICAL, DIMENSION(MESHES(1)%N_UNIQUE_SLCF) :: DUE
LOGICAL :: CC_INTERP2FACES,NEEDED
REAL(EB), POINTER, DIMENSION(:,:,:) :: B,S,QUANTITY
REAL(FB), ALLOCATABLE, DIMENSION(:) :: LOCAL_DATA
CHARACTER(200) :: QTY

IF (MESHES(1)%N_UNIQUE_SLCF==0) RETURN
IF (.NOT.ALLOCATED(VTK_SLICE_PLANE)) CALL BUILD_VTK_SLICE_MAPS

DO IQ=1,MESHES(1)%N_UNIQUE_SLCF
   IF (MESHES(1)%UNIQUE_SLICE_IS_SL3D(IQ)) THEN
      DUE(IQ) = DO_SL3D
   ELSE
      DUE(IQ) = DO_SLCF
   ENDIF
ENDDO

! The corner-average weights, and the particle fluxes some quantities need, are the same for
! every slice on a mesh, so they are built once for each mesh that has a slice to write.

WEIGHTS_LOOP: DO NM=LOWER_MESH_INDEX,UPPER_MESH_INDEX
   NEEDED = .FALSE.
   DO II=1,MESHES(1)%N_SLCF_VTK
      IF (VTK_SLICE_PLANE(II)==0) CYCLE
      IF (DUE(VTK_SLICE_PLANE(II)) .AND. VTK_SLICE_INDEX(II,NM)>0) NEEDED = .TRUE.
   ENDDO
   IF (.NOT.NEEDED) CYCLE WEIGHTS_LOOP
   CALL POINT_TO_MESH(NM)
   B => WORK1
   S => WORK2
   CALL GET_SLICE_CORNER_WEIGHTS(NM,B,S)
   IF (SLCF_PARTICLE_FLUX) CALL COMPUTE_PARTICLE_FLUXES
ENDDO WEIGHTS_LOOP

ALLOCATE(LOCAL_DATA(1024))

PLANE_LOOP: DO IQ=1,MESHES(1)%N_UNIQUE_SLCF

   IF (.NOT.DUE(IQ) .OR. .NOT.HDF_SLCF_IN(IQ)) CYCLE PLANE_LOOP

   CALL APPEND_STEP(HDF_SLCF_G5(IQ),HDF_SLCF_CRP_LIST(IQ),HDF_SLCF_PLIST_ID(IQ),HDF_SLCF_COUNTER(IQ),T,NMESHES,&
                    0_HSIZE_T,0_HSIZE_T,LEAD=HDF_SLCF_LEAD(IQ))

   ! Where each mesh's block starts within one output time.  The meshes the plane misses have
   ! empty blocks.

   N_TOTAL = 0
   DO NM=1,NMESHES
      BLOCK_START(NM) = N_TOTAL
      N_TOTAL = N_TOTAL + HDF_SLCF_G1_NPOINTS(IQ,NM)
   ENDDO

   QUANTITY_LOOP: DO II=1,MESHES(1)%N_SLCF_VTK

      IF (VTK_SLICE_PLANE(II)/=IQ) CYCLE QUANTITY_LOOP
      QTY = MESHES(1)%ALL_SLICE_QUANTITIES(II)

      N_LOCAL = 0
      N_LOCAL_TOT = 0
      MESH_LOOP: DO NM=LOWER_MESH_INDEX,UPPER_MESH_INDEX

         SLICEIND = VTK_SLICE_INDEX(II,NM)
         NP = HDF_SLCF_G1_NPOINTS(IQ,NM)
         IF (SLICEIND==0 .OR. NP<=0) CYCLE MESH_LOOP

         CALL POINT_TO_MESH(NM)
         B => WORK1
         S => WORK2
         QUANTITY => WORK7
         SL => SLICE(SLICEIND)
         DRY = SL%DRY   ! GAS_PHASE_OUTPUT reads this, as it does in DUMP_SLCF
         CC_INTERP2FACES = .NOT.SL%CELL_CENTERED .AND. TRIM(SL%SLICETYPE)/='STRUCTURED'

         ! Terrain slices are numbered in the order they appear in the mesh's slice list

         NTSL = 0
         DO N=1,SLICEIND-1
            IF (SLICE(N)%TERRAIN_SLICE) NTSL = NTSL + 1
         ENDDO

         CALL GET_SLICE_QUANTITY(T,DT,NM,SL%INDEX,SL%I1,SL%I2,SL%J1,SL%J2,SL%K1,SL%K2,SL%Y_INDEX,SL%Z_INDEX,&
                                 SL%PART_INDEX,SL%VELO_INDEX,0,SL%REAC_INDEX,SL%TERRAIN_SLICE,SL%CELL_CENTERED,&
                                 CC_INTERP2FACES,NTSL,B,S,QUANTITY,QQ,1)

         IF (N_LOCAL_TOT+NP>SIZE(LOCAL_DATA)) CALL GROW_LOCAL_DATA(N_LOCAL_TOT+NP)
         LOCAL_DATA(N_LOCAL_TOT+1:N_LOCAL_TOT+NP) = 0._FB
         NX = SL%I2 + 1 - SL%I1
         NY = SL%J2 + 1 - SL%J1
         DO K=SL%K1,SL%K2
            DO J=SL%J1,SL%J2
               DO I=SL%I1,SL%I2
                  IP = 1 + (I-SL%I1) + (J-SL%J1)*NX + (K-SL%K1)*NX*NY
                  IF (IP<=NP) LOCAL_DATA(N_LOCAL_TOT+IP) = QQ(I,J,K,1)
               ENDDO
            ENDDO
         ENDDO

         N_LOCAL = N_LOCAL + 1
         BLK_START(N_LOCAL) = BLOCK_START(NM)
         BLK_COUNT(N_LOCAL) = NP
         N_LOCAL_TOT = N_LOCAL_TOT + NP

      ENDDO MESH_LOOP

      CALL APPEND_BLOCKS(HDF_SLCF_G4(IQ),TRIM(QTY),VTK_STEP_CHUNK(HDF_SLCF_G1_NPOINTS(IQ,:)),N_TOTAL,N_LOCAL,&
                         BLK_START,BLK_COUNT,HDF_SLCF_CRP_LIST(IQ),HDF_SLCF_PLIST_ID(IQ),BASE,FDATA=LOCAL_DATA)
      CALL APPEND_STEP_INDEX(HDF_SLCF_G7(IQ),TRIM(QTY),BASE,HDF_SLCF_CRP_LIST(IQ),HDF_SLCF_PLIST_ID(IQ),&
                             LEAD=HDF_SLCF_LEAD(IQ))

   ENDDO QUANTITY_LOOP

ENDDO PLANE_LOOP

DEALLOCATE(LOCAL_DATA)

CONTAINS

!> \brief Grow the packing buffer, preserving what has already been written into it

SUBROUTINE GROW_LOCAL_DATA(NREQ)
INTEGER, INTENT(IN) :: NREQ
REAL(FB), ALLOCATABLE, DIMENSION(:) :: TMP
ALLOCATE(TMP(2*NREQ))
TMP(1:SIZE(LOCAL_DATA)) = LOCAL_DATA
CALL MOVE_ALLOC(TMP,LOCAL_DATA)
END SUBROUTINE GROW_LOCAL_DATA

END SUBROUTINE DUMP_SLCF_VTK


! \brief Dump boundary quantities into CHID_nn.bf file
!> \param T Current simulation time (s)
!> \param DT Current time step size (s)

SUBROUTINE DUMP_BNDF_VTKHDF(T,DT)
REAL(EB), INTENT(IN) :: T,DT
INTEGER :: NF,IND,IC,IW,IP,NC,I1,I2,J1,J2,K1,K2
INTEGER :: IFACT,NFACES_CUTCELLS,NVERTS_CUTCELLS,NVERTS,NFACES
INTEGER :: NM
TYPE(PATCH_TYPE), POINTER :: PA
INTEGER :: NMNM, NM1, NM2, PA_NCELLS, PA_NPOINTS
INTEGER(IB32), DIMENSION(1:2*NMESHES) :: NCELLS, NPOINTS
INTEGER, DIMENSION(1:NMESHES) :: NCELLS_OFFSET, NPOINTS_OFFSET
INTEGER :: NCELLS_ACCUM, NCELLS_START
INTEGER :: NPOINTS_ACCUM, NPOINTS_START
INTEGER :: N_BLK, N_BLK_TOT
INTEGER, ALLOCATABLE, DIMENSION(:) :: LOCATIONS, BLK_START, BLK_COUNT
REAL(FB), ALLOCATABLE, DIMENSION(:) :: QQ_PACK, ALL_DATA, BLK_DATA
INTEGER(HSIZE_T) :: BASE

ALLOCATE(BLK_START(64)) ; ALLOCATE(BLK_COUNT(64)) ; ALLOCATE(BLK_DATA(1024))

CALL APPEND_STEP(HDF_BNDF_G5,HDF_BNDF_CRP_LIST,HDF_BNDF_PLIST_ID,HDF_BNDF_COUNTER,T,2*NMESHES,0_HSIZE_T,0_HSIZE_T)

NCELLS = NCELLS_VTK
NPOINTS = NPOINTS_VTK

! Prefix sums of the per-part sizes.  Parts are laid out two per mesh: the odd part holds
! the OBST patches, the even part holds the GEOM (cut-cell) faces.

NPOINTS_ACCUM = 0
NCELLS_ACCUM = 0
DO NMNM=1,NMESHES
   NM1 = 2*NMNM-1
   NM2 = 2*NMNM
   NPOINTS_OFFSET(NMNM) = NPOINTS_ACCUM
   NCELLS_OFFSET(NMNM) = NCELLS_ACCUM
   NPOINTS_ACCUM = NPOINTS_ACCUM + NPOINTS(NM1) + NPOINTS(NM2)
   NCELLS_ACCUM = NCELLS_ACCUM + NCELLS(NM1) + NCELLS(NM2)
ENDDO

! One collective write per boundary quantity, covering every mesh this process owns.

DATA_FILE_LOOP: DO NF=1,N_BNDF

   BF => BOUNDARY_FILE(NF)
   PY => PROPERTY(BF%PROP_INDEX)
   IND  = ABS(BF%INDEX)
   N_BLK = 0
   N_BLK_TOT = 0

   MESH_LOOP_HDF: DO NMNM=LOWER_MESH_INDEX,UPPER_MESH_INDEX

      NM1 = 2*NMNM-1
      NM2 = 2*NMNM
      NM = NMNM
      CALL POINT_TO_MESH(NM)
      NPOINTS_START = NPOINTS_OFFSET(NMNM)
      NCELLS_START = NCELLS_OFFSET(NMNM)
      NPOINTS_ACCUM = NPOINTS_START
      NCELLS_ACCUM = NCELLS_START
      NC = 0
      ! Write OBST boundary data
      IF (MESHES(NM)%N_PATCH>0) THEN
         ! Fill ALL_DATA with values from all patches in mesh NM
         IF (BF%CELL_CENTERED) ALLOCATE(ALL_DATA(NCELLS(NM1)))
         IF (.NOT.BF%CELL_CENTERED) ALLOCATE(ALL_DATA(NPOINTS(NM1)))
         PATCH_LOOP1: DO IP=1,N_PATCH
            PA => PATCH(IP)
            IF (PA%OBST_INDEX<=0) CYCLE PATCH_LOOP1
            CALL GET_PA_POINTS_AND_CELLS(PA,PA_NPOINTS,PA_NCELLS)
            CALL PACK_VTK_BNDF(PA,BF,IND,PP,PPN,QQ_PACK)
            IF (BF%CELL_CENTERED) THEN
               ALL_DATA(NCELLS_ACCUM-NCELLS_START+1:NCELLS_ACCUM-NCELLS_START+PA_NCELLS) = QQ_PACK
            ELSE
               ALL_DATA(NPOINTS_ACCUM-NPOINTS_START+1:NPOINTS_ACCUM-NPOINTS_START+PA_NPOINTS) = QQ_PACK
            ENDIF
            DEALLOCATE(QQ_PACK)
            NCELLS_ACCUM = NCELLS_ACCUM + PA_NCELLS
            NPOINTS_ACCUM = NPOINTS_ACCUM + PA_NPOINTS
         ENDDO PATCH_LOOP1

         ! Stage ALL_DATA for the collective write below
         IF (BF%CELL_CENTERED) THEN
            CALL ADD_BLOCK(NCELLS_START, NCELLS(NM1), ALL_DATA)
         ELSE
            CALL ADD_BLOCK(NPOINTS_START, NPOINTS(NM1), ALL_DATA)
         ENDIF
         DEALLOCATE(ALL_DATA)
      ENDIF

      ! Write GEOM boundary data
      IF (MESHES(NM)%N_INTERNAL_CFACE_CELLS>0) THEN
         CALL GET_GEOMSIZES('INBOUND_FACES',0,0,0,0,0,0,NVERTS,NVERTS_CUTCELLS,NFACES,NFACES_CUTCELLS)
         IF (NVERTS>0 .AND. NFACES>0) THEN
            CALL PACK_VTK_GEOM(NM, BF%CELL_CENTERED, BF, ALL_DATA)
            ! Stage ALL_DATA for the collective write below
            IF (BF%CELL_CENTERED) THEN
               CALL ADD_BLOCK(NCELLS_ACCUM, NCELLS(NM2), ALL_DATA)
            ELSE
               CALL ADD_BLOCK(NPOINTS_ACCUM, NPOINTS(NM2), ALL_DATA)
            ENDIF
            DEALLOCATE(ALL_DATA)
         ENDIF
      ENDIF

   ENDDO MESH_LOOP_HDF

   IF (BF%CELL_CENTERED) THEN
      CALL APPEND_BLOCKS(HDF_BNDF_G2,TRIM(BF%SMOKEVIEW_LABEL(1:30)),VTK_STEP_CHUNK(NCELLS),SUM(NCELLS),N_BLK,&
                         BLK_START,BLK_COUNT,HDF_BNDF_CRP_LIST,HDF_BNDF_PLIST_ID,BASE,FDATA=BLK_DATA)
      CALL APPEND_STEP_INDEX(HDF_BNDF_G6,TRIM(BF%SMOKEVIEW_LABEL(1:30)),BASE,HDF_BNDF_CRP_LIST,HDF_BNDF_PLIST_ID)
   ELSE
      CALL APPEND_BLOCKS(HDF_BNDF_G4,TRIM(BF%SMOKEVIEW_LABEL(1:30)),VTK_STEP_CHUNK(NPOINTS),SUM(NPOINTS),N_BLK,&
                         BLK_START,BLK_COUNT,HDF_BNDF_CRP_LIST,HDF_BNDF_PLIST_ID,BASE,FDATA=BLK_DATA)
      CALL APPEND_STEP_INDEX(HDF_BNDF_G7,TRIM(BF%SMOKEVIEW_LABEL(1:30)),BASE,HDF_BNDF_CRP_LIST,HDF_BNDF_PLIST_ID)
   ENDIF

ENDDO DATA_FILE_LOOP

DEALLOCATE(BLK_START) ; DEALLOCATE(BLK_COUNT) ; DEALLOCATE(BLK_DATA)

CONTAINS

!> \brief Stage one contiguous block of boundary data for the collective write

SUBROUTINE ADD_BLOCK(START,COUNT,VALS)
INTEGER, INTENT(IN) :: START,COUNT
REAL(FB), DIMENSION(:), INTENT(IN) :: VALS
INTEGER, ALLOCATABLE, DIMENSION(:) :: ITMP
REAL(FB), ALLOCATABLE, DIMENSION(:) :: RTMP
IF (COUNT<=0) RETURN
IF (N_BLK+1>SIZE(BLK_START)) THEN
   ALLOCATE(ITMP(2*(N_BLK+1))) ; ITMP(1:N_BLK)=BLK_START(1:N_BLK) ; CALL MOVE_ALLOC(ITMP,BLK_START)
   ALLOCATE(ITMP(2*(N_BLK+1))) ; ITMP(1:N_BLK)=BLK_COUNT(1:N_BLK) ; CALL MOVE_ALLOC(ITMP,BLK_COUNT)
ENDIF
IF (N_BLK_TOT+COUNT>SIZE(BLK_DATA)) THEN
   ALLOCATE(RTMP(2*(N_BLK_TOT+COUNT))) ; RTMP(1:N_BLK_TOT)=BLK_DATA(1:N_BLK_TOT)
   CALL MOVE_ALLOC(RTMP,BLK_DATA)
ENDIF
N_BLK = N_BLK + 1
BLK_START(N_BLK) = START
BLK_COUNT(N_BLK) = COUNT
BLK_DATA(N_BLK_TOT+1:N_BLK_TOT+COUNT) = VALS(1:MIN(COUNT,SIZE(VALS)))
IF (COUNT>SIZE(VALS)) BLK_DATA(N_BLK_TOT+SIZE(VALS)+1:N_BLK_TOT+COUNT) = 0._FB
N_BLK_TOT = N_BLK_TOT + COUNT
END SUBROUTINE ADD_BLOCK

   !> \brief Count the points and cells a boundary patch contributes
   !>
   !> \param PA Patch to count
   !> \param PA_NPOINTS Number of points (out)
   !> \param PA_NCELLS Number of cells (out)

   SUBROUTINE GET_PA_POINTS_AND_CELLS(PA,PA_NPOINTS,PA_NCELLS)
      TYPE(PATCH_TYPE), POINTER, INTENT(IN) :: PA
      INTEGER :: L1, L2, N1, N2, NX, NY, NZ
      INTEGER, INTENT(OUT) :: PA_NPOINTS, PA_NCELLS
      ! Fill point data
      SELECT CASE(ABS(PA%IOR))
         CASE(1) ; L1=PA%JG1 ; L2=PA%JG2 ; N1=PA%KG1 ; N2=PA%KG2 ; NX=1; NY=(L2-L1); NZ=(N2-N1)
         CASE(2) ; L1=PA%IG1 ; L2=PA%IG2 ; N1=PA%KG1 ; N2=PA%KG2 ; NX=(L2-L1); NY=1; NZ=(N2-N1)
         CASE(3) ; L1=PA%IG1 ; L2=PA%IG2 ; N1=PA%JG1 ; N2=PA%JG2 ; NX=(L2-L1); NY=(N2-N1); NZ=1
      END SELECT
      PA_NPOINTS = (L2-L1+2)*(N2-N1+2)
      PA_NCELLS = (L2-L1+1)*(N2-N1+1)
   ENDSUBROUTINE GET_PA_POINTS_AND_CELLS

   !> \brief Gather one patch's boundary values into a flat array for writing
   !>
   !> \param PA Patch to gather
   !> \param BF Boundary file the quantity belongs to
   !> \param IND Output quantity index
   !> \param PP Cell centered values on the patch
   !> \param PPN Node averaged values on the patch
   !> \param QQ_PACK Gathered values, allocated here (out)

   SUBROUTINE PACK_VTK_BNDF(PA,BF,IND,PP,PPN,QQ_PACK)
      IMPLICIT NONE
      TYPE(PATCH_TYPE), POINTER, INTENT(IN) :: PA
      TYPE(BOUNDARY_FILE_TYPE), POINTER, INTENT(IN) :: BF
      REAL(FB), POINTER, DIMENSION(:,:), INTENT(IN) :: PP,PPN
      INTEGER, INTENT(IN) :: IND
      INTEGER :: ISUM,I,J,K,L,L1,L2,N,N1,N2
      REAL(FB), ALLOCATABLE, DIMENSION(:), INTENT(OUT) :: QQ_PACK
      INTEGER :: NPOINTS, NCELLS

      PP  = REAL(OUTPUT_QUANTITY(-IND)%AMBIENT_VALUE,FB)
      PPN = 0._FB
      IBK = 0

      ! Adjust PATCH indices depending on orientation

      SELECT CASE(ABS(PA%IOR))
         CASE(1) ; L1=PA%JG1 ; L2=PA%JG2 ; N1=PA%KG1 ; N2=PA%KG2
         CASE(2) ; L1=PA%IG1 ; L2=PA%IG2 ; N1=PA%KG1 ; N2=PA%KG2
         CASE(3) ; L1=PA%IG1 ; L2=PA%IG2 ; N1=PA%JG1 ; N2=PA%JG2
      END SELECT

      ! Evaluate the given boundary quantity at each cell of the current PATCH

      DO K=PA%KG1,PA%KG2
         DO J=PA%JG1,PA%JG2
            DO I=PA%IG1,PA%IG2
               IC = CELL_INDEX(I,J,K)
               IW = CELL(IC)%WALL_INDEX(-PA%IOR) ; IF (IW==0) CYCLE
               SELECT CASE(ABS(PA%IOR))
                  CASE(1) ; L=J ; N=K
                  CASE(2) ; L=I ; N=K
                  CASE(3) ; L=I ; N=J
               END SELECT
               IF (WALL(IW)%BOUNDARY_TYPE/=NULL_BOUNDARY .AND. &
                   WALL(IW)%BOUNDARY_TYPE/=INTERPOLATED_BOUNDARY .AND. .NOT.CELL(IC)%SOLID) THEN
                  IBK(L,N) = 1
                  PP(L,N)  = REAL(SOLID_PHASE_OUTPUT(IND,T,NM,BF%Y_INDEX,BF%Z_INDEX,BF%PART_INDEX,OPT_WALL_INDEX=IW,&
                                                     OPT_BNDF_INDEX=NF),FB)
               ENDIF
            ENDDO
         ENDDO
      ENDDO

      ! Integrate the boundary quantity in time

      IF (BNDF_COUNTER(NM)>0 .AND. BF%TIME_INTEGRAL_INDEX>0) THEN
         DO N=N1,N2
            DO L=L1,L2
               NC = NC + 1
               BNDF_TIME_INTEGRAL(NC,BF%TIME_INTEGRAL_INDEX) = BNDF_TIME_INTEGRAL(NC,BF%TIME_INTEGRAL_INDEX) + &
                  PP(L,N)*REAL(BNDF_CLOCK(BNDF_COUNTER(NM))-BNDF_CLOCK(BNDF_COUNTER(NM)-1),FB)
               PP(L,N) = BNDF_TIME_INTEGRAL(NC,BF%TIME_INTEGRAL_INDEX)
            ENDDO
         ENDDO
      ENDIF

      ! Interpolate the boundary quantity PP at cell corners, PPN

      IF (.NOT.BF%CELL_CENTERED) THEN
         DO N=N1-1,N2
            DO L=L1-1,L2
               IF (IBK(L,N)==1)     PPN(L,N) = PPN(L,N) + PP(L,N)
               IF (IBK(L+1,N)==1)   PPN(L,N) = PPN(L,N) + PP(L+1,N)
               IF (IBK(L,N+1)==1)   PPN(L,N) = PPN(L,N) + PP(L,N+1)
               IF (IBK(L+1,N+1)==1) PPN(L,N) = PPN(L,N) + PP(L+1,N+1)
               ISUM = IBK(L,N)+IBK(L,N+1)+IBK(L+1,N)+IBK(L+1,N+1)
               IF (ISUM>0) THEN
                  PPN(L,N) = PPN(L,N)/REAL(ISUM,FB)
               ELSE
                  PPN(L,N) = REAL(SOLID_PHASE_OUTPUT(IND,T,NM,BF%Y_INDEX,BF%Z_INDEX,BF%PART_INDEX,OPT_WALL_INDEX=0,&
                                                     OPT_BNDF_INDEX=NF),FB)
               ENDIF
            ENDDO
         ENDDO
      ENDIF

      SELECT CASE(ABS(PA%IOR))
         CASE(1) ; L1=PA%JG1 ; L2=PA%JG2 ; N1=PA%KG1 ; N2=PA%KG2;
         CASE(2) ; L1=PA%IG1 ; L2=PA%IG2 ; N1=PA%KG1 ; N2=PA%KG2;
         CASE(3) ; L1=PA%IG1 ; L2=PA%IG2 ; N1=PA%JG1 ; N2=PA%JG2;
      END SELECT
      NPOINTS = (L2-L1+2)*(N2-N1+2)
      NCELLS = (L2-L1+1)*(N2-N1+1)
      IFACT = 1
      IF (.NOT.BF%CELL_CENTERED) THEN
         ALLOCATE(QQ_PACK(NPOINTS))
         DO N = N1-1,N2
            DO L = L1-1,L2
               QQ_PACK(IFACT)=PPN(L,N)
               IFACT = IFACT+1
            ENDDO
         ENDDO
      ELSE
         ALLOCATE(QQ_PACK(NCELLS))
         DO L = L1,L2
            DO N = N1,N2
               QQ_PACK(IFACT)=PP(L,N)
               IFACT = IFACT+1
            ENDDO
         ENDDO
      ENDIF

   END SUBROUTINE PACK_VTK_BNDF

   !> \brief Gather the boundary values on a mesh's triangulated geometry
   !>
   !> \param NM Mesh number
   !> \param CELL_CENTERED True if the quantity is written on cells rather than points
   !> \param BF Boundary file the quantity belongs to
   !> \param VALS Gathered values, allocated here (out)

   SUBROUTINE PACK_VTK_GEOM(NM,CELL_CENTERED,BF,VALS)
      INTEGER, INTENT(IN) :: NM
      LOGICAL, INTENT(IN) :: CELL_CENTERED
      TYPE(BOUNDARY_FILE_TYPE), POINTER, INTENT(IN) :: BF
      REAL(FB), ALLOCATABLE, DIMENSION(:) :: VALS, VERTS, VERT_VALS
      INTEGER, ALLOCATABLE, DIMENSION(:) :: FACES, VERT_UNIQUE
      INTEGER :: IND
      INTEGER :: NFACES, NVERTS, NVALS

      IND  = ABS(BF%INDEX)
      CALL POINT_TO_MESH(NM)
      CALL GET_GEOMSIZES('INBOUND_FACES',0,0,0,0,0,0,NVERTS,NVERTS_CUTCELLS,NFACES,NFACES_CUTCELLS)

      IF (CELL_CENTERED) THEN
         NVALS = NFACES
         ALLOCATE(VALS(NFACES))
         ! get values at geometry faces
         CALL GET_GEOMVALS(CELL_CENTERED,CELL_CENTERED,'INBOUND_FACES',&
                          I1,I2,J1,J2,K1,K2,NFACES,NFACES_CUTCELLS,VALS,&
                          IND,BF%Y_INDEX,BF%Z_INDEX,BF%PART_INDEX,0,0,BF%PROP_INDEX,0,T,DT,NM,NF)
      ELSE
         NVALS = NVERTS
         ALLOCATE(VALS(MAX(NVERTS,NFACES)))

         ! get values at geometry nodes
         ALLOCATE(VERTS(3*NVERTS))
         ALLOCATE(FACES(3*NFACES))
         ALLOCATE(LOCATIONS(NFACES))
         ALLOCATE(VERT_UNIQUE(NVERTS))
         ALLOCATE(VERT_VALS(NVERTS))

         CALL GET_GEOMVALS(CELL_CENTERED,CELL_CENTERED,'INBOUND_FACES',&
                           I1,I2,J1,J2,K1,K2,NFACES,NFACES_CUTCELLS,VALS,&
                           IND,BF%Y_INDEX,BF%Z_INDEX,BF%PART_INDEX,0,0,BF%PROP_INDEX,0,T,DT,NM,NF)

         ! these two routines need to be moved and called only once
         CALL GET_GEOMINFO('INBOUND_FACES',I1,I2,J1,J2,K1,K2,NVERTS,NVERTS_CUTCELLS,NFACES,NFACES_CUTCELLS,VERTS,FACES,LOCATIONS)
         CALL MAKE_UNIQUE_VERT_ARRAY(VERTS, VERT_UNIQUE, NVERTS)

         CALL AVERAGE_FACE_VALUES(VERT_UNIQUE, VERT_VALS, NVERTS, FACES, VALS, NFACES)
         VALS(1:NVERTS) = VERT_VALS(1:NVERTS)

         DEALLOCATE(VERTS)
         DEALLOCATE(FACES)
         DEALLOCATE(LOCATIONS)
         DEALLOCATE(VERT_UNIQUE)
         DEALLOCATE(VERT_VALS)
      ENDIF
   END SUBROUTINE PACK_VTK_GEOM
END SUBROUTINE DUMP_BNDF_VTKHDF

#endif


!------------------------------------------------------------------------------
! MPI exchange of the slice information every process needs before the VTKHDF files exist.
!------------------------------------------------------------------------------


!> \brief Give every process the quantity of every VTK slice entry
!>
!> A process sets the quantity of the slice entries it reads, and leaves the others blank.
!> An entry takes the quantity of the highest process that set it.  The quantities travel
!> as bytes, with every process but that one contributing zeros, so one bitwise OR gives
!> every process the whole list.  The slice topology is that of process 0.

SUBROUTINE EXCHANGE_NSLICE_INFO

USE COMP_FUNCTIONS, ONLY: CURRENT_TIME
USE MPI_F08
INTEGER :: N,I,IERR
INTEGER, ALLOCATABLE, DIMENSION(:) :: OWNER
CHARACTER(200), ALLOCATABLE, DIMENSION(:) :: BUF
REAL(EB) :: TNOW

IF (N_MPI_PROCESSES==1 .OR. MESHES(1)%N_UNIQUE_SLCF==0) RETURN
TNOW = CURRENT_TIME()

N = MESHES(1)%N_SLCF_O*3
ALLOCATE(OWNER(N),BUF(N))
OWNER = -1
DO I=1,N
   IF (MESHES(1)%ALL_SLICE_QUANTITIES(I)/='') OWNER(I) = MY_RANK
ENDDO
CALL MPI_ALLREDUCE(MPI_IN_PLACE,OWNER,N,MPI_INTEGER,MPI_MAX,MPI_COMM_WORLD,IERR)
DO I=1,N
   BUF(I) = REPEAT(ACHAR(0),200)
   IF (OWNER(I)==MY_RANK) BUF(I) = MESHES(1)%ALL_SLICE_QUANTITIES(I)
ENDDO
CALL MPI_ALLREDUCE(MPI_IN_PLACE,BUF,200*N,MPI_BYTE,MPI_BOR,MPI_COMM_WORLD,IERR)
DO I=1,N
   IF (OWNER(I)>=0) MESHES(1)%ALL_SLICE_QUANTITIES(I) = BUF(I)
ENDDO
DEALLOCATE(OWNER,BUF)

IF (.NOT.ALLOCATED(MESHES(1)%UNIQUE_SLICE_IS_SL3D)) ALLOCATE(MESHES(1)%UNIQUE_SLICE_IS_SL3D(MESHES(1)%N_UNIQUE_SLCF))
CALL MPI_BCAST(MESHES(1)%UNIQUE_SLICE_IS_SL3D,MESHES(1)%N_UNIQUE_SLCF,MPI_LOGICAL,0,MPI_COMM_WORLD,IERR)

T_USED(11) = T_USED(11) + CURRENT_TIME() - TNOW

END SUBROUTINE EXCHANGE_NSLICE_INFO


#ifdef WITH_HDF5

!------------------------------------------------------------------------------
! Lagrangian particle output
!
! Unlike the slice, boundary and Smoke3D files, the particle geometry changes at every
! output time: particles are inserted and removed, and the ones that survive move.  The
! file is therefore a temporal VTKHDF UnstructuredGrid whose geometry arrays (Points,
! Connectivity, Offsets, Types and the per-part counts) are appended at every step
! alongside the point data.  Steps/PointOffsets, Steps/CellOffsets,
! Steps/ConnectivityIdOffsets and Steps/PartOffsets record where each step begins.  Each
! particle is one VTK_VERTEX cell, and connectivity is part-local, as it is for the
! other VTKHDF outputs.
!------------------------------------------------------------------------------


!> \brief Append one value to a dataset under the Steps group
!>
!> \param GROUP_ID Steps group, or one of the data offset groups under it
!> \param SNAME Dataset name
!> \param IVAL Value to append
!> \param CRP_LIST Dataset creation property list, used if the dataset has to be created
!> \param PLIST_ID Data transfer property list
!> \param LEAD This process contributes the value.  Process 0 does if absent.
!>
!> The values are offsets into datasets that grow at every output time, so they are 64 bit
!> integers: the data of a large case passes 2**31 values within a few dozen output times.
!> Every process of the file takes part in the collective write, but only one contributes the value.

SUBROUTINE APPEND_STEP_INDEX(GROUP_ID,SNAME,IVAL,CRP_LIST,PLIST_ID,LEAD)
USE, INTRINSIC :: ISO_C_BINDING, ONLY: C_LOC
INTEGER(HID_T), INTENT(IN) :: GROUP_ID
INTEGER(HID_T), INTENT(INOUT) :: CRP_LIST,PLIST_ID
CHARACTER(*), INTENT(IN) :: SNAME
INTEGER(HSIZE_T), INTENT(IN) :: IVAL
LOGICAL, INTENT(IN), OPTIONAL :: LEAD
INTEGER(HSIZE_T), DIMENSION(1), TARGET :: BUF
INTEGER(HID_T) :: DSET_ID,MEMSPACE,DATASPACE
INTEGER(HSIZE_T), DIMENSION(1) :: CHUNK,DIMS,MDIM,COUNT,NEW_DIMS
INTEGER :: ERROR

CHUNK = VTK_CHUNK_MIN ; DIMS = 0_HSIZE_T ; MDIM = H5S_UNLIMITED_F ; COUNT = 1_HSIZE_T
BUF = IVAL
CALL PARALLEL_INIT(H5T_STD_I64LE,GROUP_ID,SNAME,CRP_LIST,1,CHUNK,DIMS,DSET_ID,PLIST_ID,MDIM)
CALL H5DGET_SPACE_F(DSET_ID,DATASPACE,ERROR)
CALL H5SGET_SIMPLE_EXTENT_DIMS_F(DATASPACE,DIMS,MDIM,ERROR)
CALL H5SCLOSE_F(DATASPACE,ERROR)
NEW_DIMS = DIMS + COUNT
CALL H5DSET_EXTENT_F(DSET_ID,NEW_DIMS,ERROR)
CALL H5DGET_SPACE_F(DSET_ID,DATASPACE,ERROR)
CALL H5SCREATE_SIMPLE_F(1,COUNT,MEMSPACE,ERROR)
IF (LEADS_FILE(LEAD)) THEN
   CALL H5SSELECT_HYPERSLAB_F(DATASPACE,H5S_SELECT_SET_F,DIMS,COUNT,ERROR)
ELSE
   CALL H5SSELECT_NONE_F(DATASPACE,ERROR)
   CALL H5SSELECT_NONE_F(MEMSPACE,ERROR)
ENDIF
CALL H5DWRITE_F(DSET_ID,H5KIND_TO_TYPE(HSIZE_T,H5_INTEGER_KIND),C_LOC(BUF),ERROR,&
                MEM_SPACE_ID=MEMSPACE,FILE_SPACE_ID=DATASPACE,XFER_PRP=PLIST_ID)
CALL H5SCLOSE_F(MEMSPACE,ERROR)
CALL H5SCLOSE_F(DATASPACE,ERROR)
CALL VTK_DSET_RELEASE(DSET_ID,ERROR)

END SUBROUTINE APPEND_STEP_INDEX


!> \brief Append one output time to the Steps group of a time series VTKHDF file
!>
!> \param G5 VTKHDF/Steps group
!> \param CRP_LIST Dataset creation property list, used if a dataset has to be created
!> \param PLIST_ID Data transfer property list
!> \param NSTEPS Number of output times in the file, counted up here
!> \param T Current simulation time (s)
!> \param NPARTS Number of parts in the output time
!> \param PART_OFFSET Where the output time's parts begin
!> \param POINT_OFFSET Where the output time's points begin.  Its cells and connectivity begin
!>        at the same place, because the only output whose grid changes has one cell per point.
!> \param LEAD This process writes the step's offsets.  Process 0 does if absent.
!>
!> Outputs whose grid is written once pass zero offsets, so every output time refers to it.

SUBROUTINE APPEND_STEP(G5,CRP_LIST,PLIST_ID,NSTEPS,T,NPARTS,PART_OFFSET,POINT_OFFSET,LEAD)
INTEGER(HID_T), INTENT(IN) :: G5
INTEGER(HID_T), INTENT(INOUT) :: CRP_LIST,PLIST_ID,NSTEPS
REAL(EB), INTENT(IN) :: T
INTEGER, INTENT(IN) :: NPARTS
INTEGER(HSIZE_T), INTENT(IN) :: PART_OFFSET,POINT_OFFSET
LOGICAL, INTENT(IN), OPTIONAL :: LEAD
INTEGER(HID_T) :: DSET_ID
INTEGER(HSIZE_T), DIMENSION(1) :: CHUNK,DIMS,MDIM
REAL(FB), DIMENSION(1) :: VTK_T
INTEGER :: ERROR

CHUNK = VTK_CHUNK_MIN ; DIMS = 0_HSIZE_T ; MDIM = H5S_UNLIMITED_F
VTK_T = REAL(T,FB)
CALL PARALLEL_INIT(H5T_IEEE_F32LE,G5,'Values',CRP_LIST,1,CHUNK,DIMS,DSET_ID,PLIST_ID,MDIM)
CALL APPEND_RANK1_DATASET_F32(DSET_ID,PLIST_ID,VTK_T,1)
CALL VTK_DSET_RELEASE(DSET_ID,ERROR)
CALL APPEND_STEP_INDEX(G5,'NumberOfParts',INT(NPARTS,HSIZE_T),CRP_LIST,PLIST_ID,LEAD)
CALL APPEND_STEP_INDEX(G5,'PartOffsets',PART_OFFSET,CRP_LIST,PLIST_ID,LEAD)
CALL APPEND_STEP_INDEX(G5,'PointOffsets',POINT_OFFSET,CRP_LIST,PLIST_ID,LEAD)
CALL APPEND_STEP_INDEX(G5,'CellOffsets',POINT_OFFSET,CRP_LIST,PLIST_ID,LEAD)
CALL APPEND_STEP_INDEX(G5,'ConnectivityIdOffsets',POINT_OFFSET,CRP_LIST,PLIST_ID,LEAD)
NSTEPS = NSTEPS + 1
CHUNK = 1_HSIZE_T
CALL ADD_ATTRIBUTE_INT(G5,CHUNK,'NSteps',NSTEPS)

END SUBROUTINE APPEND_STEP


!> \brief Lengthen a rank one dataset and write this process's blocks of the new part in one call
!>
!> \param GROUP_ID Group holding the dataset
!> \param SNAME Dataset name
!> \param CHUNK Chunk length, used if the dataset has to be created
!> \param N_TOTAL Number of elements all processes add together
!> \param N_BLK Number of blocks this process writes
!> \param BLK_START Start of each block, relative to the previous end of the dataset
!> \param BLK_COUNT Length of each block
!> \param CRP_LIST Dataset creation property list, used if the dataset has to be created
!> \param PLIST_ID Data transfer property list
!> \param BASE Previous length of the dataset, which is where the new elements begin (out)
!> \param IDATA Integer data, blocks concatenated
!> \param FDATA Real data, as an alternative to IDATA
!> \param BDATA One-byte integer data, as an alternative to IDATA
!>
!> Extending and writing the dataset are collective, so every process calls this, with no
!> blocks if it has nothing to add.

SUBROUTINE APPEND_BLOCKS(GROUP_ID,SNAME,CHUNK,N_TOTAL,N_BLK,BLK_START,BLK_COUNT,CRP_LIST,PLIST_ID,BASE,&
                         IDATA,FDATA,BDATA)
INTEGER(HID_T), INTENT(IN) :: GROUP_ID
INTEGER(HID_T), INTENT(INOUT) :: CRP_LIST,PLIST_ID
CHARACTER(*), INTENT(IN) :: SNAME
INTEGER, INTENT(IN) :: CHUNK,N_TOTAL,N_BLK
INTEGER, DIMENSION(:), INTENT(IN) :: BLK_START,BLK_COUNT
INTEGER(HSIZE_T), INTENT(OUT) :: BASE
INTEGER, DIMENSION(*), INTENT(IN), OPTIONAL :: IDATA
REAL(FB), DIMENSION(*), INTENT(IN), OPTIONAL :: FDATA
INTEGER(IB8), DIMENSION(*), INTENT(IN), OPTIONAL :: BDATA
INTEGER(HID_T) :: DSET_ID,TYPE_ID,MEMSPACE,DATASPACE
INTEGER(HSIZE_T), DIMENSION(1) :: CDIM,MDIM,SIZE1,START1,EXTENT1
INTEGER(HSIZE_T) :: NLOC
INTEGER :: I,ERROR

TYPE_ID = H5T_STD_I32LE
IF (PRESENT(FDATA)) TYPE_ID = H5T_IEEE_F32LE
IF (PRESENT(BDATA)) TYPE_ID = H5T_STD_U8LE
CDIM = INT(MAX(1,CHUNK),HSIZE_T)
MDIM = H5S_UNLIMITED_F
START1 = 0_HSIZE_T
CALL PARALLEL_INIT(TYPE_ID,GROUP_ID,SNAME,CRP_LIST,1,CDIM,START1,DSET_ID,PLIST_ID,MDIM)

CALL H5DGET_SPACE_F(DSET_ID,DATASPACE,ERROR)
CALL H5SGET_SIMPLE_EXTENT_DIMS_F(DATASPACE,CDIM,MDIM,ERROR)
CALL H5SCLOSE_F(DATASPACE,ERROR)
BASE = CDIM(1)
SIZE1 = BASE + INT(N_TOTAL,HSIZE_T)
CALL H5DSET_EXTENT_F(DSET_ID,SIZE1,ERROR)

CALL H5DGET_SPACE_F(DSET_ID,DATASPACE,ERROR)
CALL H5SSELECT_NONE_F(DATASPACE,ERROR)
NLOC = 0_HSIZE_T
DO I=1,N_BLK
   IF (BLK_COUNT(I)<=0) CYCLE
   START1  = BASE + INT(BLK_START(I),HSIZE_T)
   EXTENT1 = INT(BLK_COUNT(I),HSIZE_T)
   CALL H5SSELECT_HYPERSLAB_F(DATASPACE,H5S_SELECT_OR_F,START1,EXTENT1,ERROR)
   NLOC = NLOC + EXTENT1(1)
ENDDO
EXTENT1 = NLOC
CALL H5SCREATE_SIMPLE_F(1,EXTENT1,MEMSPACE,ERROR)
IF (NLOC==0_HSIZE_T) CALL H5SSELECT_NONE_F(MEMSPACE,ERROR)
IF (PRESENT(BDATA)) THEN
   CALL H5DWRITE_F(DSET_ID,TYPE_ID,BDATA,EXTENT1,ERROR,MEM_SPACE_ID=MEMSPACE,FILE_SPACE_ID=DATASPACE,XFER_PRP=PLIST_ID)
ELSEIF (PRESENT(FDATA)) THEN
   CALL H5DWRITE_F(DSET_ID,TYPE_ID,FDATA,EXTENT1,ERROR,MEM_SPACE_ID=MEMSPACE,FILE_SPACE_ID=DATASPACE,XFER_PRP=PLIST_ID)
ELSE
   CALL H5DWRITE_F(DSET_ID,TYPE_ID,IDATA,EXTENT1,ERROR,MEM_SPACE_ID=MEMSPACE,FILE_SPACE_ID=DATASPACE,XFER_PRP=PLIST_ID)
ENDIF
CALL H5SCLOSE_F(MEMSPACE,ERROR)
CALL H5SCLOSE_F(DATASPACE,ERROR)
CALL VTK_DSET_RELEASE(DSET_ID,ERROR)

END SUBROUTINE APPEND_BLOCKS


!> \brief Lengthen a (3,N) dataset of points and write this process's blocks of the new part in one call
!>
!> The arguments are those of APPEND_BLOCKS, with NOFILTER to store the points uncompressed.

SUBROUTINE APPEND_POINTS(GROUP_ID,SNAME,CHUNK,N_TOTAL,N_BLK,BLK_START,BLK_COUNT,CRP_LIST,PLIST_ID,FDATA,NOFILTER)
INTEGER(HID_T), INTENT(IN) :: GROUP_ID
INTEGER(HID_T), INTENT(INOUT) :: CRP_LIST,PLIST_ID
CHARACTER(*), INTENT(IN) :: SNAME
INTEGER, INTENT(IN) :: CHUNK,N_TOTAL,N_BLK
INTEGER, DIMENSION(:), INTENT(IN) :: BLK_START,BLK_COUNT
REAL(FB), DIMENSION(*), INTENT(IN) :: FDATA
LOGICAL, INTENT(IN), OPTIONAL :: NOFILTER
INTEGER(HID_T) :: DSET_ID,MEMSPACE,DATASPACE
INTEGER(HSIZE_T), DIMENSION(2) :: CDIM,MDIM,SIZE2,START2,EXTENT2
INTEGER(HSIZE_T) :: BASE,NLOC
INTEGER :: I,ERROR

CDIM = (/3_HSIZE_T,INT(MAX(1,CHUNK),HSIZE_T)/)
MDIM = (/3_HSIZE_T,H5S_UNLIMITED_F/)
START2 = (/3_HSIZE_T,0_HSIZE_T/)
CALL PARALLEL_INIT(H5T_IEEE_F32LE,GROUP_ID,SNAME,CRP_LIST,2,CDIM,START2,DSET_ID,PLIST_ID,MDIM,NOFILTER)

CALL H5DGET_SPACE_F(DSET_ID,DATASPACE,ERROR)
CALL H5SGET_SIMPLE_EXTENT_DIMS_F(DATASPACE,CDIM,MDIM,ERROR)
CALL H5SCLOSE_F(DATASPACE,ERROR)
BASE = CDIM(2)
SIZE2 = (/3_HSIZE_T,BASE+INT(N_TOTAL,HSIZE_T)/)
CALL H5DSET_EXTENT_F(DSET_ID,SIZE2,ERROR)

CALL H5DGET_SPACE_F(DSET_ID,DATASPACE,ERROR)
CALL H5SSELECT_NONE_F(DATASPACE,ERROR)
NLOC = 0_HSIZE_T
DO I=1,N_BLK
   IF (BLK_COUNT(I)<=0) CYCLE
   START2  = (/0_HSIZE_T,BASE+INT(BLK_START(I),HSIZE_T)/)
   EXTENT2 = (/3_HSIZE_T,INT(BLK_COUNT(I),HSIZE_T)/)
   CALL H5SSELECT_HYPERSLAB_F(DATASPACE,H5S_SELECT_OR_F,START2,EXTENT2,ERROR)
   NLOC = NLOC + EXTENT2(2)
ENDDO

EXTENT2 = (/3_HSIZE_T,NLOC/)
CALL H5SCREATE_SIMPLE_F(2,EXTENT2,MEMSPACE,ERROR)
IF (NLOC==0_HSIZE_T) CALL H5SSELECT_NONE_F(MEMSPACE,ERROR)
CALL H5DWRITE_F(DSET_ID,H5T_IEEE_F32LE,FDATA,EXTENT2,ERROR,&
                MEM_SPACE_ID=MEMSPACE,FILE_SPACE_ID=DATASPACE,XFER_PRP=PLIST_ID)

CALL H5SCLOSE_F(MEMSPACE,ERROR)
CALL H5SCLOSE_F(DATASPACE,ERROR)
CALL VTK_DSET_RELEASE(DSET_ID,ERROR)

END SUBROUTINE APPEND_POINTS


!> \brief Create one VTKHDF particle file per Lagrangian particle class
!> \brief Record a particle class's colour on the file's VTKHDF group
!>
!> \param N Particle class index
!>
!> Three floats, written once when the file is created, so the file still says what
!> colour the class is without the generated ParaView script alongside it.
!>
!> An HDF5 attribute rather than a FieldData array: FieldData is temporal in a VTKHDF
!> time series, so an array there needs a Steps/FieldDataOffsets entry for every step,
!> and without one the reader fails the entire read request rather than skipping it.

SUBROUTINE WRITE_PART_COLOR(N)
INTEGER, INTENT(IN) :: N
INTEGER(HSIZE_T), DIMENSION(1) :: ADIMS
REAL(FB), DIMENSION(3) :: RGB
RGB = GET_PART_CLASS_COLOR(N)
ADIMS = (/3_HSIZE_T/)
CALL ADD_ATTRIBUTE_F32(HDF_PART_G1(N),ADIMS,1,'COLOR',RGB)
END SUBROUTINE WRITE_PART_COLOR


!> \brief Create one VTKHDF file per particle class
!>
!> Unlike the other outputs the particle geometry changes at every output time, so
!> only the file and its groups are made here; the points arrive with the data.

SUBROUTINE INITIALIZE_VTKHDF_PART()

CHARACTER(FN_LENGTH) :: FILENAME
INTEGER :: N

IF (N_LAGRANGIAN_CLASSES<1) RETURN

ALLOCATE(HDF_PART_FILE_ID(N_LAGRANGIAN_CLASSES))
ALLOCATE(HDF_PART_PLIST_ID(N_LAGRANGIAN_CLASSES))
ALLOCATE(HDF_PART_CRP_LIST(N_LAGRANGIAN_CLASSES))
ALLOCATE(HDF_PART_G1(N_LAGRANGIAN_CLASSES)) ; ALLOCATE(HDF_PART_G2(N_LAGRANGIAN_CLASSES))
ALLOCATE(HDF_PART_G3(N_LAGRANGIAN_CLASSES)) ; ALLOCATE(HDF_PART_G4(N_LAGRANGIAN_CLASSES))
ALLOCATE(HDF_PART_G5(N_LAGRANGIAN_CLASSES)) ; ALLOCATE(HDF_PART_G6(N_LAGRANGIAN_CLASSES))
ALLOCATE(HDF_PART_G7(N_LAGRANGIAN_CLASSES))
ALLOCATE(HDF_PART_COUNTER(N_LAGRANGIAN_CLASSES))
HDF_PART_COUNTER = 0

DO N=1,N_LAGRANGIAN_CLASSES
   LPC => LAGRANGIAN_PARTICLE_CLASS(N)
   WRITE(FILENAME,'(A,A,A,A)') TRIM(VTK_DIR)//TRIM(CHID),'_PART_',TRIM(LPC%ID),'.vtkhdf'
   CALL CREATE_OPEN_VTKHDF_SERIES(FILENAME,HDF_PART_FILE_ID(N),HDF_PART_PLIST_ID(N),&
      HDF_PART_G1(N),HDF_PART_G2(N),HDF_PART_G3(N),HDF_PART_G4(N),&
      HDF_PART_G5(N),HDF_PART_G6(N),HDF_PART_G7(N))
   CALL WRITE_PART_COLOR(N)
ENDDO

END SUBROUTINE INITIALIZE_VTKHDF_PART


!> \brief Reopen the particle VTKHDF files, when the files are not held open

SUBROUTINE OPEN_VTKHDF_PART()
CHARACTER(FN_LENGTH) :: FILENAME
INTEGER :: N
DO N=1,N_LAGRANGIAN_CLASSES
   LPC => LAGRANGIAN_PARTICLE_CLASS(N)
   WRITE(FILENAME,'(A,A,A,A)') TRIM(VTK_DIR)//TRIM(CHID),'_PART_',TRIM(LPC%ID),'.vtkhdf'
   CALL OPEN_VTKHDF_SERIES(FILENAME,HDF_PART_FILE_ID(N),HDF_PART_PLIST_ID(N),&
      HDF_PART_G1(N),HDF_PART_G2(N),HDF_PART_G3(N),HDF_PART_G4(N),&
      HDF_PART_G5(N),HDF_PART_G6(N),HDF_PART_G7(N))
ENDDO
END SUBROUTINE OPEN_VTKHDF_PART


!> \brief Close the particle VTKHDF files

SUBROUTINE CLOSE_VTKHDF_PART()
INTEGER :: N
IF (.NOT.ALLOCATED(HDF_PART_FILE_ID)) RETURN
DO N=1,N_LAGRANGIAN_CLASSES
   CALL CLOSE_VTKHDF_SERIES(HDF_PART_FILE_ID(N),&
      HDF_PART_G1(N),HDF_PART_G2(N),HDF_PART_G3(N),HDF_PART_G4(N),&
      HDF_PART_G5(N),HDF_PART_G6(N),HDF_PART_G7(N))
ENDDO
END SUBROUTINE CLOSE_VTKHDF_PART


!> \brief Append one time step of Lagrangian particle data to the VTKHDF particle files
!> \param T Current simulation time (s)

SUBROUTINE DUMP_PART_VTKHDF(T)

USE MEMORY_FUNCTIONS, ONLY: CHKMEMERR
REAL(EB), INTENT(IN) :: T
INTEGER :: N,NN,NM,IP,NPP,IZERO,IERR,IOFF,NQ,NPTS_STEP,NOFF_STEP,N_LOCAL,N_MESH_LOCAL,NLOC_PTS,NP_LOCAL,NB,NCHUNK
INTEGER(HSIZE_T) :: POINT_BASE,PART_BASE
INTEGER, ALLOCATABLE, DIMENSION(:) :: NPOINTS,POINT_OFFSET,OFFS_OFFSET,TA,CONN,OFFS,&
                                      BLK_START,BLK_COUNT,OBLK_START,OBLK_COUNT
REAL(FB), ALLOCATABLE, DIMENSION(:,:) :: VERTICES
REAL(FB), ALLOCATABLE, DIMENSION(:,:) :: QP
INTEGER(IB8), ALLOCATABLE, DIMENSION(:) :: TYPES
INTEGER(HSIZE_T) :: BASE
TYPE (BOUNDARY_COORD_TYPE), POINTER :: BC

IF (N_LAGRANGIAN_CLASSES<1) RETURN

ALLOCATE(NPOINTS(NMESHES)) ; ALLOCATE(POINT_OFFSET(NMESHES)) ; ALLOCATE(OFFS_OFFSET(NMESHES))
N_MESH_LOCAL = MAX(1,UPPER_MESH_INDEX-LOWER_MESH_INDEX+1)
ALLOCATE(BLK_START(N_MESH_LOCAL))  ; ALLOCATE(BLK_COUNT(N_MESH_LOCAL))
ALLOCATE(OBLK_START(N_MESH_LOCAL)) ; ALLOCATE(OBLK_COUNT(N_MESH_LOCAL))

CLASS_LOOP: DO N=1,N_LAGRANGIAN_CLASSES

   LPC => LAGRANGIAN_PARTICLE_CLASS(N)
   NQ = LPC%N_QUANTITIES

   ! Count this rank's particles of class N in each mesh it owns, then make the counts
   ! known to every rank with a single reduction.

   NPOINTS = 0
   DO NM=LOWER_MESH_INDEX,UPPER_MESH_INDEX
      CALL POINT_TO_MESH(NM)
      NPP = 0
      DO IP=1,NLP
         LP=>LAGRANGIAN_PARTICLE(IP)
         IF (LP%SHOW .AND. LP%CLASS_INDEX==N) NPP = NPP + 1
      ENDDO
      NPOINTS(NM) = NPP
   ENDDO
   IF (N_MPI_PROCESSES>1) &
      CALL MPI_ALLREDUCE(MPI_IN_PLACE,NPOINTS,NMESHES,MPI_INTEGER,MPI_MAX,MPI_COMM_WORLD,IERR)

   NPTS_STEP = 0
   NOFF_STEP = 0
   DO NM=1,NMESHES
      POINT_OFFSET(NM) = NPTS_STEP
      OFFS_OFFSET(NM)  = NOFF_STEP
      NPTS_STEP = NPTS_STEP + NPOINTS(NM)
      NOFF_STEP = NOFF_STEP + NPOINTS(NM) + 1   ! NCELLS+1 offsets per part
   ENDDO

   ! Per-part counts.  Every process knows them for every mesh, so process 0 writes the whole
   ! block and the others contribute nothing; the call itself stays collective.

   NB = 0
   IF (MY_RANK==0) NB = 1
   BLK_START(1) = 0 ; BLK_COUNT(1) = NMESHES
   NCHUNK = MAX(NMESHES,INT(VTK_CHUNK_MIN))
   CALL APPEND_BLOCKS(HDF_PART_G1(N),'NumberOfPoints',NCHUNK,NMESHES,NB,BLK_START,BLK_COUNT,&
                      HDF_PART_CRP_LIST(N),HDF_PART_PLIST_ID(N),PART_BASE,IDATA=NPOINTS)
   CALL APPEND_BLOCKS(HDF_PART_G1(N),'NumberOfCells',NCHUNK,NMESHES,NB,BLK_START,BLK_COUNT,&
                      HDF_PART_CRP_LIST(N),HDF_PART_PLIST_ID(N),BASE,IDATA=NPOINTS)
   CALL APPEND_BLOCKS(HDF_PART_G1(N),'NumberOfConnectivityIds',NCHUNK,NMESHES,NB,BLK_START,BLK_COUNT,&
                      HDF_PART_CRP_LIST(N),HDF_PART_PLIST_ID(N),BASE,IDATA=NPOINTS)

   ! Gather this rank's particles

   NLOC_PTS = SUM(NPOINTS(LOWER_MESH_INDEX:UPPER_MESH_INDEX))
   ALLOCATE(VERTICES(3,MAX(1,NLOC_PTS)))
   ALLOCATE(TA(MAX(1,NLOC_PTS)),STAT=IZERO)    ; CALL ChkMemErr('DUMP','TA',IZERO)
   ALLOCATE(CONN(MAX(1,NLOC_PTS)))
   ALLOCATE(TYPES(MAX(1,NLOC_PTS)))
   ALLOCATE(OFFS(MAX(1,NLOC_PTS+N_MESH_LOCAL)))
   ALLOCATE(QP(MAX(1,NLOC_PTS),MAX(1,NQ)),STAT=IZERO) ; CALL ChkMemErr('DUMP','QP',IZERO)

   N_LOCAL = 0
   NPP = 0
   IOFF = 0
   LOCAL_MESH_LOOP: DO NM=LOWER_MESH_INDEX,UPPER_MESH_INDEX
      CALL POINT_TO_MESH(NM)
      N_LOCAL = N_LOCAL + 1
      BLK_START(N_LOCAL)  = POINT_OFFSET(NM)
      BLK_COUNT(N_LOCAL)  = NPOINTS(NM)
      OBLK_START(N_LOCAL) = OFFS_OFFSET(NM)
      OBLK_COUNT(N_LOCAL) = NPOINTS(NM) + 1
      ! Connectivity and Offsets are part-local, as they are for the other VTKHDF outputs
      NP_LOCAL = 0
      IOFF = IOFF + 1
      OFFS(IOFF) = 0
      LOAD_LOOP: DO IP=1,NLP
         LP=>LAGRANGIAN_PARTICLE(IP)
         IF (.NOT.LP%SHOW .OR. LP%CLASS_INDEX/=N) CYCLE LOAD_LOOP
         IF (NP_LOCAL>=NPOINTS(NM)) EXIT LOAD_LOOP
         BC=>BOUNDARY_COORD(LP%BC_INDEX)
         NPP = NPP + 1
         NP_LOCAL = NP_LOCAL + 1
         TA(NPP) = LP%TAG
         TYPES(NPP) = 1_IB8            ! VTK_VERTEX
         CONN(NPP) = NP_LOCAL - 1
         IOFF = IOFF + 1
         OFFS(IOFF) = NP_LOCAL
         VERTICES(1:3,NPP) = REAL((/BC%X,BC%Y,BC%Z/),FB)
         DO NN=1,NQ
            QP(NPP,NN) = REAL(PARTICLE_OUTPUT(NM,T,LPC%QUANTITIES_INDEX(NN),IP,&
               Y_INDEX=LPC%QUANTITIES_Y_INDEX(NN),Z_INDEX=LPC%QUANTITIES_Z_INDEX(NN)),FB)
         ENDDO
      ENDDO LOAD_LOOP
   ENDDO LOCAL_MESH_LOOP

   ! Append the geometry and the point data, one collective write per array

   ! Particle coordinates are scattered, so deflate returns about 1.2x on them for the full
   ! CPU price.  The arrays around them return 4x to 130x and stay compressed.

   CALL APPEND_POINTS(HDF_PART_G1(N),'Points',VTK_PART_CHUNK,NPTS_STEP,N_LOCAL,BLK_START,BLK_COUNT,&
                       HDF_PART_CRP_LIST(N),HDF_PART_PLIST_ID(N),VERTICES,NOFILTER=.TRUE.)
   CALL APPEND_BLOCKS(HDF_PART_G1(N),'Connectivity',VTK_PART_CHUNK,NPTS_STEP,N_LOCAL,BLK_START,BLK_COUNT,&
                      HDF_PART_CRP_LIST(N),HDF_PART_PLIST_ID(N),BASE,IDATA=CONN)
   CALL APPEND_BLOCKS(HDF_PART_G1(N),'Offsets',VTK_PART_CHUNK,NOFF_STEP,N_LOCAL,OBLK_START,OBLK_COUNT,&
                      HDF_PART_CRP_LIST(N),HDF_PART_PLIST_ID(N),BASE,IDATA=OFFS)
   CALL APPEND_BLOCKS(HDF_PART_G1(N),'Types',VTK_PART_CHUNK,NPTS_STEP,N_LOCAL,BLK_START,BLK_COUNT,&
                      HDF_PART_CRP_LIST(N),HDF_PART_PLIST_ID(N),POINT_BASE,BDATA=TYPES)

   CALL APPEND_BLOCKS(HDF_PART_G4(N),'TAG',VTK_PART_CHUNK,NPTS_STEP,N_LOCAL,BLK_START,BLK_COUNT,&
                      HDF_PART_CRP_LIST(N),HDF_PART_PLIST_ID(N),BASE,IDATA=TA)
   CALL APPEND_STEP_INDEX(HDF_PART_G7(N),'TAG',BASE,HDF_PART_CRP_LIST(N),HDF_PART_PLIST_ID(N))
   DO NN=1,NQ
      CALL APPEND_BLOCKS(HDF_PART_G4(N),TRIM(LPC%SMOKEVIEW_LABEL(NN)),VTK_PART_CHUNK,NPTS_STEP,&
                         N_LOCAL,BLK_START,BLK_COUNT,HDF_PART_CRP_LIST(N),HDF_PART_PLIST_ID(N),BASE,&
                         FDATA=QP(:,NN))
      CALL APPEND_STEP_INDEX(HDF_PART_G7(N),TRIM(LPC%SMOKEVIEW_LABEL(NN)),BASE,HDF_PART_CRP_LIST(N),&
                             HDF_PART_PLIST_ID(N))
   ENDDO

   ! One cell per particle, so the output time's cells and connectivity start where its points do

   CALL APPEND_STEP(HDF_PART_G5(N),HDF_PART_CRP_LIST(N),HDF_PART_PLIST_ID(N),HDF_PART_COUNTER(N),T,NMESHES,&
                    PART_BASE,POINT_BASE)

   DEALLOCATE(VERTICES) ; DEALLOCATE(TA)
   DEALLOCATE(CONN) ; DEALLOCATE(TYPES) ; DEALLOCATE(OFFS) ; DEALLOCATE(QP)

ENDDO CLASS_LOOP

DEALLOCATE(NPOINTS) ; DEALLOCATE(POINT_OFFSET) ; DEALLOCATE(OFFS_OFFSET)
DEALLOCATE(BLK_START) ; DEALLOCATE(BLK_COUNT) ; DEALLOCATE(OBLK_START) ; DEALLOCATE(OBLK_COUNT)

END SUBROUTINE DUMP_PART_VTKHDF

#endif


END MODULE VTK_FDS_INTERFACE

