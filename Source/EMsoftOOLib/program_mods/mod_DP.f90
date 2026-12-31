! ###################################################################
! Copyright (c) 2013-2025, Marc De Graef Research Group/Carnegie Mellon University
! All rights reserved.
!
! Redistribution and use in source and binary forms, with or without modification, are 
! permitted provided that the following conditions are met:
!
!     - Redistributions of source code must retain the above copyright notice, this list 
!        of conditions and the following disclaimer.
!     - Redistributions in binary form must reproduce the above copyright notice, this 
!        list of conditions and the following disclaimer in the documentation and/or 
!        other materials provided with the distribution.
!     - Neither the names of Marc De Graef, Carnegie Mellon University nor the names 
!        of its contributors may be used to endorse or promote products derived from 
!        this software without specific prior written permission.
!
! THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS" 
! AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE 
! IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE 
! ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE 
! LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL 
! DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR 
! SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER 
! CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, 
! OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE 
! USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
! ###################################################################

module mod_DP
  !! author: MDG 
  !! version: 1.0 
  !! date: 10/21/26
  !!
  !! class definition for the EMDP program
  !!
  !! This program computes a dynamical electron diffraction pattern.
  !! The incident wave vector can be defined by real components with
  !! respect to the crystal reference frame, or by Euler angles (this is
  !! useful for computations that involve SEM voltages and EBSD data).
  !! nHOLZ defines how many HOLZ layers need to be taken into account,
  !! both positive and negative.
  !!

use mod_kinds
use mod_global

IMPLICIT NONE 

! namelist for the EMDP program
type, public :: DPNameListType
  character(fnlen)        :: xtalname 
  character(fnlen)        :: tifffile
  character(fnlen)        :: outname
  character(fnlen)        :: kdefinition
  real(kind=dbl)          :: kvector(3)
  real(kind=dbl)          :: EulerAngles(3)
  real(kind=dbl)          :: sigma
  real(kind=dbl)          :: Voltage 
  real(kind=dbl)          :: dmin
  real(kind=dbl)          :: thickness
  real(kind=dbl)          :: CameraLength
  real(kind=dbl)          :: Gaussianw
  real(kind=dbl)          :: L 
  real(kind=dbl)          :: delta
  real(kind=dbl)          :: xpc
  real(kind=dbl)          :: ypc
  real(kind=dbl)          :: thetac
  integer(kind=irg)       :: npx 
  integer(kind=irg)       :: npy 
  integer(kind=irg)       :: nHOLZ 
  integer(kind=irg)       :: nthreads
end type DPNameListType

! class definition
type, public :: DP_T
private 
  character(fnlen)       :: nmldeffile = 'EMDP.nml'
  type(DPNameListType)  :: nml 

contains
private 
  procedure, pass(self) :: readNameList_
  procedure, pass(self) :: writeHDFNameList_
  procedure, pass(self) :: getNameList_
  procedure, pass(self) :: DP_
  procedure, pass(self) :: setxtalname_
  procedure, pass(self) :: getxtalname_
  procedure, pass(self) :: settifffile_
  procedure, pass(self) :: gettifffile_
  procedure, pass(self) :: setoutname_
  procedure, pass(self) :: getoutname_
  procedure, pass(self) :: setkdefinition_
  procedure, pass(self) :: getkdefinition_
  procedure, pass(self) :: setkvector_
  procedure, pass(self) :: getkvector_
  procedure, pass(self) :: setEulerAngles_
  procedure, pass(self) :: getEulerAngles_
  procedure, pass(self) :: setVoltage_
  procedure, pass(self) :: getVoltage_
  procedure, pass(self) :: setsigma_
  procedure, pass(self) :: getsigma_
  procedure, pass(self) :: setdmin_
  procedure, pass(self) :: getdmin_
  procedure, pass(self) :: setthickness_
  procedure, pass(self) :: getthickness_
  procedure, pass(self) :: setCameraLength_
  procedure, pass(self) :: getCameraLength_
  procedure, pass(self) :: setGaussianw_
  procedure, pass(self) :: getGaussianw_
  procedure, pass(self) :: setL_
  procedure, pass(self) :: getL_
  procedure, pass(self) :: setdelta_
  procedure, pass(self) :: getdelta_
  procedure, pass(self) :: setxpc_
  procedure, pass(self) :: getxpc_
  procedure, pass(self) :: setypc_
  procedure, pass(self) :: getypc_
  procedure, pass(self) :: setthetac_
  procedure, pass(self) :: getthetac_
  procedure, pass(self) :: setnpx_
  procedure, pass(self) :: getnpx_
  procedure, pass(self) :: setnpy_
  procedure, pass(self) :: getnpy_
  procedure, pass(self) :: setnHOLZ_
  procedure, pass(self) :: getnHOLZ_
  procedure, pass(self) :: setnthreads_
  procedure, pass(self) :: getnthreads_

  generic, public :: setxtalname => setxtalname_
  generic, public :: getxtalname => getxtalname_
  generic, public :: settifffile => settifffile_
  generic, public :: gettifffile => gettifffile_
  generic, public :: setoutname => setoutname_
  generic, public :: getoutname => getoutname_
  generic, public :: setkdefinition => setkdefinition_
  generic, public :: getkdefinition => getkdefinition_
  generic, public :: setkvector => setkvector_
  generic, public :: getkvector => getkvector_
  generic, public :: setEulerAngles => setEulerAngles_
  generic, public :: getEulerAngles => getEulerAngles_
  generic, public :: setVoltage => setVoltage_
  generic, public :: getVoltage => getVoltage_
  generic, public :: setsigma => setsigma_
  generic, public :: getsigma => getsigma_
  generic, public :: setdmin => setdmin_
  generic, public :: getdmin => getdmin_
  generic, public :: setthickness => setthickness_
  generic, public :: getthickness => getthickness_
  generic, public :: setCameraLength => setCameraLength_
  generic, public :: getCameraLength => getCameraLength_
  generic, public :: setGaussianw => setGaussianw_
  generic, public :: getGaussianw => getGaussianw_
  generic, public :: setL => setL_
  generic, public :: getL => getL_
  generic, public :: setdelta => setdelta_
  generic, public :: getdelta => getdelta_
  generic, public :: setxpc => setxpc_
  generic, public :: getxpc => getxpc_
  generic, public :: setypc => setypc_
  generic, public :: getypc => getypc_
  generic, public :: setthetac => setthetac_
  generic, public :: getthetac => getthetac_
  generic, public :: setnpx => setnpx_
  generic, public :: getnpx => getnpx_
  generic, public :: setnpy => setnpy_
  generic, public :: getnpy => getnpy_
  generic, public :: setnHOLZ => setnHOLZ_
  generic, public :: getnHOLZ => getnHOLZ_
  generic, public :: setnthreads => setnthreads_
  generic, public :: getnthreads => getnthreads_
  generic, public :: getNameList => getNameList_
  generic, public :: writeHDFNameList => writeHDFNameList_
  generic, public :: readNameList => readNameList_
  generic, public :: DP => DP_

end type DP_T

! the constructor routine for this class 
interface DP_T
  module procedure DP_constructor
end interface DP_T

contains

!--------------------------------------------------------------------------
type(DP_T) function DP_constructor( nmlfile ) result(DP)
!DEC$ ATTRIBUTES DLLEXPORT :: DP_constructor
!! author: MDG 
!! version: 1.0 
!! date: 10/21/26
!!
!! constructor for the DP_T Class; reads the name list 
 
IMPLICIT NONE

character(fnlen), OPTIONAL   :: nmlfile 

call DP%readNameList(nmlfile)

end function DP_constructor

!--------------------------------------------------------------------------
subroutine DP_destructor(self) 
!! author: MDG 
!! version: 1.0 
!! date: 10/21/26
!!
!! destructor for the DP_T Class
 
IMPLICIT NONE

type(DP_T), INTENT(INOUT)  :: self 

call reportDestructor('DP_T')

end subroutine DP_destructor

!--------------------------------------------------------------------------
subroutine readNameList_(self, nmlfile, initonly)
!DEC$ ATTRIBUTES DLLEXPORT :: readNameList_
!! author: MDG 
!! version: 1.0 
!! date: 10/21/26
!!
!! read the namelist from an nml file for the DP_T Class 

use mod_io 
use mod_EMsoft

IMPLICIT NONE 

class(DP_T), INTENT(INOUT)           :: self
character(fnlen),INTENT(IN)          :: nmlfile
 !! full path to namelist file 
logical,OPTIONAL,INTENT(IN)          :: initonly
 !! fill in the default values only; do not read the file

type(EMsoft_T)                       :: EMsoft 
type(IO_T)                           :: Message       
logical                              :: skipread = .FALSE.

character(fnlen)                     :: xtalname 
character(fnlen)                     :: tifffile
character(fnlen)                     :: outname
character(fnlen)                     :: kdefinition
real(kind=dbl)                       :: kvector(3)
real(kind=dbl)                       :: EulerAngles(3)
real(kind=dbl)                       :: Voltage 
real(kind=dbl)                       :: sigma
real(kind=dbl)                       :: dmin
real(kind=dbl)                       :: thickness
real(kind=dbl)                       :: CameraLength
real(kind=dbl)                       :: Gaussianw
real(kind=dbl)                       :: L 
real(kind=dbl)                       :: delta
real(kind=dbl)                       :: xpc
real(kind=dbl)                       :: ypc
real(kind=dbl)                       :: thetac
integer(kind=irg)                    :: npx 
integer(kind=irg)                    :: npy 
integer(kind=irg)                    :: nHOLZ 
integer(kind=irg)                    :: nthreads

namelist /DPlist/ xtalname, tifffile,kdefinition, EulerAngles, Voltage, CameraLength, thickness, kvector, &
                  Gaussianw, L, delta, xpc, ypc, thetac, npx, npy, nHOLZ, outname, nthreads, dmin, sigma

xtalname  = 'undefined'
tifffile = 'undefined'
outname = 'undefined'
kdefinition = 'vector'          ! or 'Euler'
kvector = (/ 0.D0, 0.D0, 1.D0 /)
EulerAngles = (/ 0.D0, 0.D0, 0.D0 /)
Voltage  = 20.D0                   ! kV
sigma = 70.D0                    ! degrees
dmin = 0.05D0                     ! nm
thickness = 100.D0               ! nm
CameraLength = 1000.D0           ! mm
Gaussianw = 1.D0
L  = 16000.D0
delta = 50.D0
xpc = 0.D0
ypc = 0.D0
thetac = 10.D0
npx = 640
npy = 480
nHOLZ  = 2
nthreads = 1

if (present(initonly)) then
  if (initonly) skipread = .TRUE.
end if

if (.not.skipread) then
! read the namelist file
open(UNIT=dataunit,FILE=trim(nmlfile),DELIM='apostrophe',STATUS='old')
read(UNIT=dataunit,NML=DPlist)
close(UNIT=dataunit,STATUS='keep')

! check for required entries
 if (trim(tifffile).eq.'undefined') then
  call Message%printError('readNameList:',' tiff file name is undefined in '//nmlfile)
 end if

 if (trim(xtalname).eq.'undefined') then
  call Message%printError('readNameList:',' xtalname is undefined in '//nmlfile)
 end if
end if

self%nml%xtalname  = xtalname
self%nml%tifffile = tifffile
self%nml%outname = outname
self%nml%kdefinition = kdefinition
self%nml%kvector = kvector
self%nml%EulerAngles = EulerAngles
self%nml%Voltage  = Voltage
self%nml%sigma  = sigma
self%nml%dmin  = dmin
self%nml%thickness  = thickness
self%nml%CameraLength = CameraLength
self%nml%Gaussianw = Gaussianw
self%nml%L  = L
self%nml%delta = delta
self%nml%xpc = xpc
self%nml%ypc = ypc
self%nml%thetac = thetac
self%nml%npx  = npx
self%nml%npy  = npy
self%nml%nHOLZ  = nHOLZ
self%nml%nthreads  = nthreads

end subroutine readNameList_

!--------------------------------------------------------------------------
function getNameList_(self) result(nml)
!DEC$ ATTRIBUTES DLLEXPORT :: getNameList_
!! author: MDG 
!! version: 1.0 
!! date: 10/21/26
!!
!! pass the namelist for the DP_T Class to the calling program

IMPLICIT NONE 

class(DP_T), INTENT(INOUT)          :: self
type(DPNameListType)                :: nml

nml = self%nml

end function getNameList_

!--------------------------------------------------------------------------
recursive subroutine writeHDFNameList_(self, HDF, HDFnames)
!DEC$ ATTRIBUTES DLLEXPORT :: writeHDFNameList_
!! author: MDG 
!! version: 1.0 
!! date: 10/21/26
!!
!! write namelist to HDF file

use mod_HDFsupport
use mod_HDFnames
use stringconstants 

use ISO_C_BINDING

IMPLICIT NONE

class(DP_T), INTENT(INOUT)        :: self 
type(HDF_T), INTENT(INOUT)              :: HDF
type(HDFnames_T), INTENT(INOUT)         :: HDFnames

integer(kind=irg),parameter             :: n_int = 3, n_real = 11 
integer(kind=irg)                       :: hdferr,  io_int(n_int)
real(kind=dbl)                          :: io_real(n_real)
character(20)                           :: intlist(n_int), reallist(n_real)
character(fnlen)                        :: dataset, sval(1),groupname
character(fnlen,kind=c_char)            :: line2(1)

associate( enl => self%nml )

! create the group for this namelist
hdferr = HDF%createGroup(HDFnames%get_NMLlist())

! write all the single integers
io_int = (/ enl%npx, enl%nHOLZ, enl%nthreads /)
intlist(1) = 'npx'
intlist(2) = 'nHOLZ'
intlist(3) = 'nthreads'
call HDF%writeNMLintegers(io_int, intlist, n_int)

! write all the single reals
io_real = (/ enl%L, enl%thetac, enl%delta, enl%xpc, enl%ypc, enl%Voltage, enl%CameraLength, enl%Gaussianw, enl%dmin, &
             enl%thickness, enl%sigma /)
reallist(1) = 'L'
reallist(2) = 'thetac'
reallist(3) = 'delta'
reallist(4) = 'xpc'
reallist(5) = 'ypc'
reallist(6) = 'Voltage'
reallist(7) = 'CameraLength'
reallist(8) = 'Gaussianw'
reallist(9) = 'dmin'
reallist(10) = 'thickness'
reallist(11) = 'sigma'
! call HDF%writeNMLreals(io_real, reallist, n_real)
call HDF%writeNMLdbles(io_real, reallist, n_real)

! 3-vector
dataset = 'kvector'
hdferr = HDF%writeDatasetDoubleArray(dataset, enl%kvector, 3)
if (hdferr.ne.0) call HDF%error_check('writeHDFNameList: unable to create kvector dataset', hdferr)

dataset = 'EulerAngles'
hdferr = HDF%writeDatasetDoubleArray(dataset, enl%EulerAngles, 3)
if (hdferr.ne.0) call HDF%error_check('writeHDFNameList: unable to create EulerAngles dataset', hdferr)

! write all the strings
dataset = SC_xtalname
line2(1) = trim(enl%xtalname)
hdferr = HDF%writeDatasetStringArray(dataset, line2, 1)
if (hdferr.ne.0) call HDF%error_check('writeHDFNameList: unable to create xtalname dataset', hdferr)

dataset = 'tifffile'
line2(1) = trim(enl%tifffile)
hdferr = HDF%writeDatasetStringArray(dataset, line2, 1)
if (hdferr.ne.0) call HDF%error_check('writeHDFNameList: unable to create tifffile dataset', hdferr)

dataset = 'outname'
line2(1) = trim(enl%outname)
hdferr = HDF%writeDatasetStringArray(dataset, line2, 1)
if (hdferr.ne.0) call HDF%error_check('writeHDFNameList: unable to create outname dataset', hdferr)

dataset = 'kdefinition'
line2(1) = trim(enl%kdefinition)
hdferr = HDF%writeDatasetStringArray(dataset, line2, 1)
if (hdferr.ne.0) call HDF%error_check('writeHDFNameList: unable to create kdefinition dataset', hdferr)

! and pop this group off the stack
call HDF%pop()

end associate

end subroutine writeHDFNameList_

!--------------------------------------------------------------------------
subroutine setxtalname_(self,inp)
!DEC$ ATTRIBUTES DLLEXPORT :: setxtalname_
!! author: MDG
!! version: 1.0
!! date: 10/21/26
!!
!! set xtalname in the DP_T class

IMPLICIT NONE

class(DP_T), INTENT(INOUT)     :: self
character(fnlen), INTENT(IN)       :: inp

self%nml%xtalname = trim(inp)

end subroutine setxtalname_

!--------------------------------------------------------------------------
function getxtalname_(self) result(out)
!DEC$ ATTRIBUTES DLLEXPORT :: getxtalname_
!! author: MDG
!! version: 1.0
!! date: 10/21/26
!!
!! get xtalname from the DP_T class

IMPLICIT NONE

class(DP_T), INTENT(INOUT)     :: self
character(fnlen)                   :: out

out = trim(self%nml%xtalname)

end function getxtalname_

!--------------------------------------------------------------------------
subroutine settifffile_(self,inp)
!DEC$ ATTRIBUTES DLLEXPORT :: settifffile_
!! author: MDG
!! version: 1.0
!! date: 10/21/26
!!
!! set tifffile in the DP_T class

IMPLICIT NONE

class(DP_T), INTENT(INOUT)     :: self
character(fnlen), INTENT(IN)       :: inp

self%nml%tifffile = trim(inp)

end subroutine settifffile_

!--------------------------------------------------------------------------
function gettifffile_(self) result(out)
!DEC$ ATTRIBUTES DLLEXPORT :: gettifffile_
!! author: MDG
!! version: 1.0
!! date: 10/21/26
!!
!! get tifffile from the DP_T class

IMPLICIT NONE

class(DP_T), INTENT(INOUT)     :: self
character(fnlen)                   :: out

out = trim(self%nml%tifffile)

end function gettifffile_

!--------------------------------------------------------------------------
subroutine setoutname_(self,inp)
!DEC$ ATTRIBUTES DLLEXPORT :: setoutname_
!! author: MDG
!! version: 1.0
!! date: 10/21/26
!!
!! set outname in the DP_T class

IMPLICIT NONE

class(DP_T), INTENT(INOUT)     :: self
character(fnlen), INTENT(IN)       :: inp

self%nml%outname = trim(inp)

end subroutine setoutname_

!--------------------------------------------------------------------------
function getoutname_(self) result(out)
!DEC$ ATTRIBUTES DLLEXPORT :: getoutname_
!! author: MDG
!! version: 1.0
!! date: 10/21/26
!!
!! get outname from the DP_T class

IMPLICIT NONE

class(DP_T), INTENT(INOUT)     :: self
character(fnlen)                   :: out

out = trim(self%nml%outname)

end function getoutname_

!--------------------------------------------------------------------------
subroutine setkdefinition_(self,inp)
!DEC$ ATTRIBUTES DLLEXPORT :: setkdefinition_
!! author: MDG
!! version: 1.0
!! date: 10/21/26
!!
!! set kdefinition in the DP_T class

IMPLICIT NONE

class(DP_T), INTENT(INOUT)     :: self
character(fnlen), INTENT(IN)       :: inp

self%nml%kdefinition = trim(inp)

end subroutine setkdefinition_

!--------------------------------------------------------------------------
function getkdefinition_(self) result(out)
!DEC$ ATTRIBUTES DLLEXPORT :: getkdefinition_
!! author: MDG
!! version: 1.0
!! date: 10/21/26
!!
!! get kdefinition from the DP_T class

IMPLICIT NONE

class(DP_T), INTENT(INOUT)     :: self
character(fnlen)                   :: out

out = trim(self%nml%kdefinition)

end function getkdefinition_

!--------------------------------------------------------------------------
subroutine setkvector_(self,inp)
!DEC$ ATTRIBUTES DLLEXPORT :: setkvector_
!! author: MDG
!! version: 1.0
!! date: 10/21/26
!!
!! set kvector in the DP_T class

IMPLICIT NONE

class(DP_T), INTENT(INOUT)     :: self
real(kind=dbl), INTENT(IN)       :: inp(3)

self%nml%kvector = inp

end subroutine setkvector_

!--------------------------------------------------------------------------
function getkvector_(self) result(out)
!DEC$ ATTRIBUTES DLLEXPORT :: getkvector_
!! author: MDG
!! version: 1.0
!! date: 10/21/26
!!
!! get kvector from the DP_T class

IMPLICIT NONE

class(DP_T), INTENT(INOUT)     :: self
real(kind=dbl)                   :: out(3)

out = self%nml%kvector

end function getkvector_

!--------------------------------------------------------------------------
subroutine setEulerAngles_(self,inp)
!DEC$ ATTRIBUTES DLLEXPORT :: setEulerAngles_
!! author: MDG
!! version: 1.0
!! date: 10/21/26
!!
!! set EulerAngles in the DP_T class

IMPLICIT NONE

class(DP_T), INTENT(INOUT)     :: self
real(kind=dbl), INTENT(IN)       :: inp(3)

self%nml%EulerAngles = inp

end subroutine setEulerAngles_

!--------------------------------------------------------------------------
function getEulerAngles_(self) result(out)
!DEC$ ATTRIBUTES DLLEXPORT :: getEulerAngles_
!! author: MDG
!! version: 1.0
!! date: 10/21/26
!!
!! get EulerAngles from the DP_T class

IMPLICIT NONE

class(DP_T), INTENT(INOUT)     :: self
real(kind=dbl)                   :: out(3)

out = self%nml%EulerAngles

end function getEulerAngles_

!--------------------------------------------------------------------------
subroutine setVoltage_(self,inp)
!DEC$ ATTRIBUTES DLLEXPORT :: setVoltage_
!! author: MDG
!! version: 1.0
!! date: 10/21/26
!!
!! set Voltage in the DP_T class

IMPLICIT NONE

class(DP_T), INTENT(INOUT)     :: self
real(kind=dbl), INTENT(IN)       :: inp

self%nml%Voltage = inp

end subroutine setVoltage_

!--------------------------------------------------------------------------
function getVoltage_(self) result(out)
!DEC$ ATTRIBUTES DLLEXPORT :: getVoltage_
!! author: MDG
!! version: 1.0
!! date: 10/21/26
!!
!! get Voltage from the DP_T class

IMPLICIT NONE

class(DP_T), INTENT(INOUT)     :: self
real(kind=dbl)                   :: out

out = self%nml%Voltage

end function getVoltage_

!--------------------------------------------------------------------------
subroutine setsigma_(self,inp)
!DEC$ ATTRIBUTES DLLEXPORT :: setsigma_
!! author: MDG
!! version: 1.0
!! date: 10/21/26
!!
!! set sigma in the DP_T class

IMPLICIT NONE

class(DP_T), INTENT(INOUT)     :: self
real(kind=dbl), INTENT(IN)       :: inp

self%nml%sigma = inp

end subroutine setsigma_

!--------------------------------------------------------------------------
function getsigma_(self) result(out)
!DEC$ ATTRIBUTES DLLEXPORT :: getsigma_
!! author: MDG
!! version: 1.0
!! date: 10/21/26
!!
!! get sigma from the DP_T class

IMPLICIT NONE

class(DP_T), INTENT(INOUT)     :: self
real(kind=dbl)                   :: out

out = self%nml%sigma

end function getsigma_

!--------------------------------------------------------------------------
subroutine setdmin_(self,inp)
!DEC$ ATTRIBUTES DLLEXPORT :: setdmin_
!! author: MDG
!! version: 1.0
!! date: 10/21/26
!!
!! set dmin in the DP_T class

IMPLICIT NONE

class(DP_T), INTENT(INOUT)     :: self
real(kind=dbl), INTENT(IN)       :: inp

self%nml%dmin = inp

end subroutine setdmin_

!--------------------------------------------------------------------------
function getdmin_(self) result(out)
!DEC$ ATTRIBUTES DLLEXPORT :: getdmin_
!! author: MDG
!! version: 1.0
!! date: 10/21/26
!!
!! get dmin from the DP_T class

IMPLICIT NONE

class(DP_T), INTENT(INOUT)     :: self
real(kind=dbl)                   :: out

out = self%nml%dmin

end function getdmin_

!--------------------------------------------------------------------------
subroutine setthickness_(self,inp)
!DEC$ ATTRIBUTES DLLEXPORT :: setthickness_
!! author: MDG
!! version: 1.0
!! date: 10/21/26
!!
!! set thickness in the DP_T class

IMPLICIT NONE

class(DP_T), INTENT(INOUT)     :: self
real(kind=dbl), INTENT(IN)       :: inp

self%nml%thickness = inp

end subroutine setthickness_

!--------------------------------------------------------------------------
function getthickness_(self) result(out)
!DEC$ ATTRIBUTES DLLEXPORT :: getthickness_
!! author: MDG
!! version: 1.0
!! date: 10/21/26
!!
!! get thickness from the DP_T class

IMPLICIT NONE

class(DP_T), INTENT(INOUT)     :: self
real(kind=dbl)                   :: out

out = self%nml%thickness

end function getthickness_

!--------------------------------------------------------------------------
subroutine setCameraLength_(self,inp)
!DEC$ ATTRIBUTES DLLEXPORT :: setCameraLength_
!! author: MDG
!! version: 1.0
!! date: 10/21/26
!!
!! set CameraLength in the DP_T class

IMPLICIT NONE

class(DP_T), INTENT(INOUT)     :: self
real(kind=dbl), INTENT(IN)       :: inp

self%nml%CameraLength = inp

end subroutine setCameraLength_

!--------------------------------------------------------------------------
function getCameraLength_(self) result(out)
!DEC$ ATTRIBUTES DLLEXPORT :: getCameraLength_
!! author: MDG
!! version: 1.0
!! date: 10/21/26
!!
!! get CameraLength from the DP_T class

IMPLICIT NONE

class(DP_T), INTENT(INOUT)     :: self
real(kind=dbl)                   :: out

out = self%nml%CameraLength

end function getCameraLength_

!--------------------------------------------------------------------------
subroutine setGaussianw_(self,inp)
!DEC$ ATTRIBUTES DLLEXPORT :: setGaussianw_
!! author: MDG
!! version: 1.0
!! date: 10/21/26
!!
!! set Gaussianw in the DP_T class

IMPLICIT NONE

class(DP_T), INTENT(INOUT)     :: self
real(kind=dbl), INTENT(IN)       :: inp

self%nml%Gaussianw = inp

end subroutine setGaussianw_

!--------------------------------------------------------------------------
function getGaussianw_(self) result(out)
!DEC$ ATTRIBUTES DLLEXPORT :: getGaussianw_
!! author: MDG
!! version: 1.0
!! date: 10/21/26
!!
!! get Gaussianw from the DP_T class

IMPLICIT NONE

class(DP_T), INTENT(INOUT)     :: self
real(kind=dbl)                   :: out

out = self%nml%Gaussianw

end function getGaussianw_

!--------------------------------------------------------------------------
subroutine setL_(self,inp)
!DEC$ ATTRIBUTES DLLEXPORT :: setL_
!! author: MDG
!! version: 1.0
!! date: 10/21/26
!!
!! set L in the DP_T class

IMPLICIT NONE

class(DP_T), INTENT(INOUT)     :: self
real(kind=dbl), INTENT(IN)       :: inp

self%nml%L = inp

end subroutine setL_

!--------------------------------------------------------------------------
function getL_(self) result(out)
!DEC$ ATTRIBUTES DLLEXPORT :: getL_
!! author: MDG
!! version: 1.0
!! date: 10/21/26
!!
!! get L from the DP_T class

IMPLICIT NONE

class(DP_T), INTENT(INOUT)     :: self
real(kind=dbl)                   :: out

out = self%nml%L

end function getL_

!--------------------------------------------------------------------------
subroutine setdelta_(self,inp)
!DEC$ ATTRIBUTES DLLEXPORT :: setdelta_
!! author: MDG
!! version: 1.0
!! date: 10/21/26
!!
!! set delta in the DP_T class

IMPLICIT NONE

class(DP_T), INTENT(INOUT)     :: self
real(kind=dbl), INTENT(IN)       :: inp

self%nml%delta = inp

end subroutine setdelta_

!--------------------------------------------------------------------------
function getdelta_(self) result(out)
!DEC$ ATTRIBUTES DLLEXPORT :: getdelta_
!! author: MDG
!! version: 1.0
!! date: 10/21/26
!!
!! get delta from the DP_T class

IMPLICIT NONE

class(DP_T), INTENT(INOUT)     :: self
real(kind=dbl)                   :: out

out = self%nml%delta

end function getdelta_

!--------------------------------------------------------------------------
subroutine setxpc_(self,inp)
!DEC$ ATTRIBUTES DLLEXPORT :: setxpc_
!! author: MDG
!! version: 1.0
!! date: 10/21/26
!!
!! set xpc in the DP_T class

IMPLICIT NONE

class(DP_T), INTENT(INOUT)     :: self
real(kind=dbl), INTENT(IN)       :: inp

self%nml%xpc = inp

end subroutine setxpc_

!--------------------------------------------------------------------------
function getxpc_(self) result(out)
!DEC$ ATTRIBUTES DLLEXPORT :: getxpc_
!! author: MDG
!! version: 1.0
!! date: 10/21/26
!!
!! get xpc from the DP_T class

IMPLICIT NONE

class(DP_T), INTENT(INOUT)     :: self
real(kind=dbl)                   :: out

out = self%nml%xpc

end function getxpc_

!--------------------------------------------------------------------------
subroutine setypc_(self,inp)
!DEC$ ATTRIBUTES DLLEXPORT :: setypc_
!! author: MDG
!! version: 1.0
!! date: 10/21/26
!!
!! set ypc in the DP_T class

IMPLICIT NONE

class(DP_T), INTENT(INOUT)     :: self
real(kind=dbl), INTENT(IN)       :: inp

self%nml%ypc = inp

end subroutine setypc_

!--------------------------------------------------------------------------
function getypc_(self) result(out)
!DEC$ ATTRIBUTES DLLEXPORT :: getypc_
!! author: MDG
!! version: 1.0
!! date: 10/21/26
!!
!! get ypc from the DP_T class

IMPLICIT NONE

class(DP_T), INTENT(INOUT)     :: self
real(kind=dbl)                   :: out

out = self%nml%ypc

end function getypc_

!--------------------------------------------------------------------------
subroutine setthetac_(self,inp)
!DEC$ ATTRIBUTES DLLEXPORT :: setthetac_
!! author: MDG
!! version: 1.0
!! date: 10/21/26
!!
!! set thetac in the DP_T class

IMPLICIT NONE

class(DP_T), INTENT(INOUT)     :: self
real(kind=dbl), INTENT(IN)       :: inp

self%nml%thetac = inp

end subroutine setthetac_

!--------------------------------------------------------------------------
function getthetac_(self) result(out)
!DEC$ ATTRIBUTES DLLEXPORT :: getthetac_
!! author: MDG
!! version: 1.0
!! date: 10/21/26
!!
!! get thetac from the DP_T class

IMPLICIT NONE

class(DP_T), INTENT(INOUT)     :: self
real(kind=dbl)                   :: out

out = self%nml%thetac

end function getthetac_

!--------------------------------------------------------------------------
subroutine setnpx_(self,inp)
!DEC$ ATTRIBUTES DLLEXPORT :: setnpx_
!! author: MDG
!! version: 1.0
!! date: 10/21/26
!!
!! set npx in the DP_T class

IMPLICIT NONE

class(DP_T), INTENT(INOUT)     :: self
integer(kind=irg), INTENT(IN)       :: inp

self%nml%npx = inp

end subroutine setnpx_

!--------------------------------------------------------------------------
function getnpx_(self) result(out)
!DEC$ ATTRIBUTES DLLEXPORT :: getnpx_
!! author: MDG
!! version: 1.0
!! date: 10/21/26
!!
!! get npx from the DP_T class

IMPLICIT NONE

class(DP_T), INTENT(INOUT)     :: self
integer(kind=irg)                   :: out

out = self%nml%npx

end function getnpx_

!--------------------------------------------------------------------------
subroutine setnpy_(self,inp)
!DEC$ ATTRIBUTES DLLEXPORT :: setnpy_
!! author: MDG
!! version: 1.0
!! date: 10/21/26
!!
!! set npy in the DP_T class

IMPLICIT NONE

class(DP_T), INTENT(INOUT)     :: self
integer(kind=irg), INTENT(IN)       :: inp

self%nml%npy = inp

end subroutine setnpy_

!--------------------------------------------------------------------------
function getnpy_(self) result(out)
!DEC$ ATTRIBUTES DLLEXPORT :: getnpy_
!! author: MDG
!! version: 1.0
!! date: 10/21/26
!!
!! get npy from the DP_T class

IMPLICIT NONE

class(DP_T), INTENT(INOUT)     :: self
integer(kind=irg)                   :: out

out = self%nml%npy

end function getnpy_

!--------------------------------------------------------------------------
subroutine setnHOLZ_(self,inp)
!DEC$ ATTRIBUTES DLLEXPORT :: setnHOLZ_
!! author: MDG
!! version: 1.0
!! date: 10/21/26
!!
!! set nHOLZ in the DP_T class

IMPLICIT NONE

class(DP_T), INTENT(INOUT)     :: self
integer(kind=irg), INTENT(IN)       :: inp

self%nml%nHOLZ = inp

end subroutine setnHOLZ_

!--------------------------------------------------------------------------
function getnHOLZ_(self) result(out)
!DEC$ ATTRIBUTES DLLEXPORT :: getnHOLZ_
!! author: MDG
!! version: 1.0
!! date: 10/21/26
!!
!! get nHOLZ from the DP_T class

IMPLICIT NONE

class(DP_T), INTENT(INOUT)     :: self
integer(kind=irg)                   :: out

out = self%nml%nHOLZ

end function getnHOLZ_

!--------------------------------------------------------------------------
subroutine setnthreads_(self,inp)
!DEC$ ATTRIBUTES DLLEXPORT :: setnthreads_
!! author: MDG
!! version: 1.0
!! date: 10/21/26
!!
!! set nthreads in the DP_T class

IMPLICIT NONE

class(DP_T), INTENT(INOUT)     :: self
integer(kind=irg), INTENT(IN)       :: inp

self%nml%nthreads = inp

end subroutine setnthreads_

!--------------------------------------------------------------------------
function getnthreads_(self) result(out)
!DEC$ ATTRIBUTES DLLEXPORT :: getnthreads_
!! author: MDG
!! version: 1.0
!! date: 10/21/26
!!
!! get nthreads from the DP_T class

IMPLICIT NONE

class(DP_T), INTENT(INOUT)     :: self
integer(kind=irg)                   :: out

out = self%nml%nthreads

end function getnthreads_

!--------------------------------------------------------------------------
subroutine DP_(self, EMsoft, progname, HDFnames)
!DEC$ ATTRIBUTES DLLEXPORT :: DP_
!! author: MDG 
!! version: 1.0 
!! date: 10/21/26
!!
!! perform the computations

use mod_EMsoft
use mod_initializers
use mod_HDFnames
use HDF5
use mod_HDFsupport
use mod_quaternions
use mod_rotations
use mod_gvectors
use mod_kvectors
use mod_OMPsupport
use mod_timing
use mod_HOLZ
use mod_image
use stringconstants
use mod_io
use mod_crystallography
use mod_symmetry
use mod_diffraction
use mod_math
use mod_PGA3D
use mod_PGA3Dsupport
use mod_math
use ISO_C_BINDING
use, intrinsic                  :: iso_fortran_env

IMPLICIT NONE 

class(DP_T), INTENT(INOUT)      :: self
type(EMsoft_T), INTENT(INOUT)   :: EMsoft
character(fnlen), INTENT(INOUT) :: progname 
type(HDFnames_T), INTENT(INOUT) :: HDFnames

type(Cell_T)                    :: cell
type(reflisttype),pointer       :: firstw, nexts, rl, rltmpa, rltmpb
type(gvectors_T)                :: reflist
type(BetheParameterType)        :: BetheParameters
type(gnode),save                :: rlp
type(DynType),save              :: Dyn
type(Diffraction_T)             :: Diff, lDiff
type(HDF_T)                     :: HDF
type(kvectorlist),pointer       :: klist, ktmp
type(kvectors_T)                :: kvec
type(Timing_T)                  :: timer
type(SpaceGroup_T)              :: SG
type(IO_T)                      :: Message
type(HOLZ_T)                    :: HOLZ
type(q_T)                       :: qu
type(a_T)                       :: ax
type(e_T)                       :: eu
type(o_T)                       :: om
type(Quaternion_T)              :: q1, q2, q3 

integer(kind=irg)               :: istat, i, j, k, nat(maxpasym), isym, SamplingType, nthreads, numset, &
                                   imh, imk, iml, icnt, io_int(3), ii, h, l, ind(3), npoints, w, w2, delx, dely
real(kind=dbl),allocatable      :: Vgg(:), gvec(:,:), Vg(:), dpoints(:,:), detector(:,:), xx(:,:), yy(:,:), box(:,:), lne(:)
integer(kind=irg),allocatable   :: good(:), hkl(:,:)
logical                         :: usehex, verbose, first 
real(kind=dbl)                  :: LL, a, b, c, d, x,y,z, ord, ct, st, dmin, voltage, axisangle(4), io_real(3), omega(3,3), &
                                   dhkl, thr, mLambda, g(3), gc(3), xyz(4), Q(4,4), MM(4,4), Qtilt(4,4), Dvec(3), dproj, c2, d2, &
                                   k0, Dvecnorm, scale, dx, dy, ux, uy, uz, wx, wy, wz, pdotu, pdotw, px, py, mi, ma, &
                                   lowerk0, upperk0 
type(PGA3D_T)                   :: mv_plane, mv_plane_n, mv_line, mv, pt, mv_pp, origin, rotor1, crystalrotor, &
                                   rotora, rotorb, rotorc, samplerotor, fullrotor, EwaldC, mv_T, BB, dir, &
                                   mv_sampleplane, mv_detectornormal, mv_detectorcenter, coneaxis, mv_u, mv_v, mv_w, mv_detectorplane
character(15)                   :: tstrb, tstre 
character(fnlen)                :: xtalname, TIFF_filename

! declare variables for use in object oriented image module
integer                         :: iostat
character(len=128)              :: iomsg
logical                         :: isInteger
type(image_t)                   :: im
integer(int8)                   :: i8 (3,4)
integer(int8), allocatable      :: TIFF_image(:,:)

! simplify the notation a little
associate( dpnl => self%nml )

scale = 1.D0

call openFortranHDFInterface()
! set the HDF group names for this program
HDF = HDF_T()
HDFnames = HDFnames_T()

call setRotationPrecision( 'd' )

! initialize the timing routines
timer = Timing_T()
tstrb = timer%getTimeString()

call timer%Time_tick(1)

voltage         = dpnl%voltage
dmin            = dpnl%dmin
xtalname        = trim(dpnl%xtalname)
nthreads        = dpnl%nthreads

! ===========================================================================================
! CRYSTALLOGRAPHY
! ===========================================================================================
verbose = .TRUE.

cell = cell_T( )
call cell%setFileName(dpnl%xtalname)

! Diff = Diffraction_T( voltage, cell )
call Diff%setrlpmethod('WK')
call Diff%setV( voltage )

call Initialize_Cell(cell, Diff, SG, Dyn, EMsoft, real(dmin), verbose, noLUT=.TRUE.)
call Diff%CalcWaveLength( cell )
mLambda = Diff%getWaveLength()

! set the foil normal (not clear what this should be for EBSD ... )
Dyn%FN = (/ 0.D0, 0.D0, 1.D0 /)
call cell%NormVec(Dyn%FN, 'd')
! thick(1) = dpnl%thickness

! generate a list of hkl indices

! We'll use 3DPGA to compute the locations of the spots on the detector
call PGA3D_initialize()

! get the center of the Ewald sphere
write (*,*) ' wave length = ', mLambda
k0 = scale/mlambda
EwaldC = point(0.D0, 0.D0, k0)
call EwaldC%log( ' Ewald sphere center ')

! compute the range of reflections for the lookup table and allocate the table
! The master list is easily created by brute force


!=============================================
!=============================================
! determination of rotation quaternions for the sample and detector frames
if (trim(dpnl%kdefinition).eq.'vector') then 
  call Message%printMessage( ' vector direction not yet implemented ')
else
! the sequence of computations is as follows:
! 1. for each reciprocal lattice vector with non-zero structure factor
! 2. apply the reciprocal structure matrix to get to Cartesian coordinates
! 3. apply the Euler angle rotation using a rotor
! 4. convert these coordinates to the Cartesian sample reference frame (rotor)
! 5. check the excitation error and only get the coordinates if it is very small
! 6. convert coordinates to a line and meet the detector plane.
!
! convert the Euler angles to a 3D rotor !!!
  call Message%printMessage(' Converting Euler angles to a PGA rotor ')
  eu = e_T( edinp = dpnl%EulerAngles*dtor )
  ax = eu%ea()
  qu = eu%eq()
  write (*,*) ' quaternion = ',qu%q_copyd()
  axisangle = ax%a_copyd() 
  io_real(1:3) = -axisangle(1:3) 
  call Message%WriteValue( ' rotation axis  : ', io_real, 3)
  io_real(1) = axisangle(4)/dtor 
  call Message%WriteValue( ' rotation angle : ', io_real, 1)
! the rotation axis must be negated due to the way orientation transformations are defined
  mv_line = line( -axisangle(1), -axisangle(2), -axisangle(3) )
  mv_line = mv_line%normalized()
  crystalrotor = rotor( axisangle(4), mv_line )
  call crystalrotor%log( ' crystal rotor ' )

! next we move the sample reference frame used in the master patterns 
! to the Cartesian frame via two rotations, one around x, the other around z
! This frame has x parallel to TD, and z anti-parallel to the incident beam;
! y makes the frame right-handed
  mv_pp = line(1.D0, 0.D0, 0.D0)
  rotora = rotor( dpnl%sigma*dtor, mv_pp ) ! clockwise
  mv_pp = line(0.D0, 0.D0, 1.D0)
  rotorb = rotor( -cPi * 0.5D0, mv_pp )    ! counter-clockwise
  call rotora%log( ' rotor a ')
  call rotorb%log( ' rotor b ')
  samplerotor = rotorb * rotora
  call samplerotor%log( ' sample rotor ')
end if
!=============================================
!=============================================

! next, we rotate all the g-vectors by the crystalrotor, and then by the samplerotor
fullrotor = samplerotor * crystalrotor 
call fullrotor%log( 'full rotor : ')

! The detector is at a distance LL [microns] from the origin and tilted from vertical
! by the angle thetac.
LL = dpnl%L
ct = cos(dpnl%thetac*dtor)
st = sin(dpnl%thetac*dtor)
a = 0.D0 
b = ct
c = st
d = LL

! this is the geometric center of the detector
mv_detectorcenter = point(0.D0,-LL*ct,-LL*st)
call mv_detectorcenter%log(' detector center point ')

! generate the infinite plane in which the detector lies
! first we need two ideal points that correspond to the directions
! of the edges of the detector.  The edge along x will always
! be horizontal, but the detector tilt will tilt the side edge.
mv_u = point(1.D0,0.D0,0.D0,ideal=.TRUE.)
mv_w = point(0.D0,-st,ct,ideal=.TRUE.)
call mv_u%log( ' mv_u = ')
call mv_w%log( ' mv_w = ')

! take the triple wedge product to generate the infinite detector plane
mv_detectorplane = mv_detectorcenter.vee.mv_u.vee.mv_w
mv_detectorplane = mv_detectorplane%normalized()
call mv_detectorplane%log(' detector plane ')

! normal to the detector plane
mv_detectornormal = E0 * mv_detectorplane
call mv_detectornormal%log(' detector plane normal ')
call E0%log( ' E0 = ')

! next we construct the translator
mv_T = PGA3D_T( 1.D0, 0 )
do i=5,7
  a = mv_detectornormal%getcomp(i) * LL * 0.5D0 
  call mv_T%setcomp( a, i )
end do 
call mv_T%log(' translator ')

! this needs to be modified so that only spots close to the Ewald sphere
! are considered in the list... then we'll compute the Fourier coefficients
! only for those reflections
 imh = 1
 do
   dhkl = 1.0/cell%CalcLength((/dble(imh) ,0.D0, 0.D0/), 'r')
   if (dhkl.lt.dpnl%dmin) EXIT
   imh = imh + 1
 end do
 imk = 1
 do
   dhkl = 1.0/cell%CalcLength((/0.D0,dble(imk),0.D0/), 'r')
   if (dhkl.lt.dpnl%dmin) EXIT
   imk = imk + 1
 end do
 iml = 1
 do
   dhkl = 1.0/cell%CalcLength((/0.D0,0.D0,dble(iml)/), 'r')
   if (dhkl.lt.dpnl%dmin) EXIT
   iml = iml + 1
 end do

io_int(1:3) = (/ imh, imk, iml /)
call Message%WriteValue(' reflection range : ',io_int,3)

! allocate all arrays
 ii = (2*imh+1)*(2*imk+1)*(2*iml+1)
 allocate(gvec(3,ii))
 allocate(Vgg(ii))

! loop through all (hkl) values
 icnt = 1
 thr = 1.0D-7
 upperk0 = k0*1.01D0
 lowerk0 = k0*0.99D0

 allocate( good(ii), dpoints(2,ii), Vg(ii), hkl(3,ii) )
 good = 0
 dpoints = 0.D0 
 Vg = 0.D0

 do h=-imh,imh
  ind(1)=-h
  do k=-imk,imk
   ind(2)=-k
   do l=-iml,iml
     ind(3)=-l

! is this point close to the Ewald sphere after correcting for the sample orientation?
      g(1:3)=dble( (/ h, k, l /) )
      call cell%TransSpace(g,gc,'r','c')
      mv_pp = line( gc(1),gc(2),gc(3) ).sandwich.fullrotor
      g(1:3) = scale * (/ mv_pp%getcomp(10),  mv_pp%getcomp(9), mv_pp%getcomp(8) /)
! next we get the distance to the Ewald sphere; we check this by computing the 
! distance from the point g to the center of the Ewald sphere. If this distance 
! is close to the wave number, then the point is close to the ES and we keep it
      mv_pp = point(g(1),g(2),g(3))
      mv = mv_pp.vee.EwaldC
      d = mv%norm()
      ! if ( (d.ge.lowerk0).and.(d.le.upperk0).and.(g(2).lt.0.D0) ) then  ! we have a good point
      if ( (d.ge.lowerk0).and.(d.le.upperk0) ) then  ! we have a good point
! next we make sure that this point is on the detector side
        mv_pp = mv_pp%normalized()
        mv_pp = mv_detectorplane.vee.mv_pp
        d = mv_pp%norm()
        if (d.lt.LL) then 
! g-vector (Miller indices converted to Cartesian frame)
          gvec(1:3,icnt) = g(1:3)
          hkl(1:3,icnt) = (/ h, k, l /)
          good(icnt) = 1
! increment counter
          icnt=icnt+1
        end if
      end if
   end do
  end do
 end do

 icnt=icnt-1
 io_int(1)=ii
 call Message%WriteValue(' Total number of g-vectors considered = ', io_int, 1, "(I8)")

 npoints = sum(good)
 io_int(1) = npoints
 call Message%WriteValue(' g-vectors close to the Ewald sphere = ', io_int, 1, "(I6)")

! ---------- end of symmetry and crystallography section
!=============================================
!=============================================

! these are now coordinates in the Cartesian reference frame; they represent
! the reciprocal lattice. We need to determine lines through the center 
! of the Ewald sphere and through each reciprocal lattice point that has 
! a negative y coordinate and lies inside a cone centered on the origin
! and with the pattern center on its axis. The opening angle is determined
! from the detector pixel size and the number of pixels. That will produce 
! a short list of all the reflections that fall on the detector.  Those 
! intersection points are then moved to a parallel plane through the origin,
! and the detector tilt is then undone.  Then we draw all the remaining points.



! half the maximum detector dimension in microns and from that the cone
! semi angle; adjust this by a factor of 1.5 to make sure it is large enough
dx = 0.5D0 * dpnl%npx*dpnl%delta
dy = 0.5D0 * dpnl%npy*dpnl%delta

call getpoint( mv_u, ux, uy, uz )
call getpoint( mv_w, wx, wy, wz )

origin = point(0.D0,0.D0,0.D0)

do k=1, icnt 
! we only test points with good=1
  if (good(k).eq.1) then
    dir = point(gvec(1,k), gvec(2,k), gvec(3,k)-k0, ideal=.TRUE.)
    mv_line = origin.vee.dir
    pt = mv_line.wedge.mv_detectorplane
    pt = pt%normalized()
    ! pt = pt.muls.(1.D0/pt%getcomp(14))
! extract coordinates and perform standard dot product
    call getpoint( pt, x, y, z )
! get the vector components in the detector plane and
! correct for the pattern center
    pdotu = ux*x+uy*y+uz*z + dpnl%xpc*dpnl%delta
    pdotw = wx*x+wy*y+wz*z + dpnl%ypc*dpnl%delta
    if ( (abs(pdotu).le.dx).and.(abs(pdotw).le.dy) ) then 
      dpoints(1:2,k) = (/ pdotu, pdotw /) / dpnl%delta
      ! compute the Fourier coefficient
      ind = hkl(1:3,k)
      call Diff%CalcUcg(cell, ind)
      rlp = Diff%getrlp()

! ignore the reciprocal lattice point if Vgg is small
      if (rlp%Vmod.ge.thr) then
! store the Fourier coefficient of the lattice potential
        if (abs(h)+abs(k)+abs(l).eq.0) then
          Vg(k) = 0.0
        else
          Vg(k)= (rlp%Vmod**2)**1.5D0 !exp(rlp%Vmod**2)
        end if
      end if 
      good(k) = 1
    else
      good(k) = 0
    end if
  end if
end do 
deallocate( gvec, Vgg )

npoints = sum(good)
io_int(1) = npoints
call Message%WriteValue(' Total number of points on detector ', io_int, 1)

call Message%printMessage(' all points transformed to x-z plane ')

! next allocate the detector and make it a bit oversize
w = 11 
w2 = w/2
allocate( xx(w,w), yy(w,w), lne(w) )
lne = (/ (dble(i), i=-w2,w2) /)
do i=1,w 
  xx(1:w,i) = lne 
  yy(i,1:w) = lne 
end do
allocate( detector( -dpnl%npx/2-w:dpnl%npx/2+w, -dpnl%npy/2-w:dpnl%npy/2+w ), box(w,w) )

do k=1,icnt
  if (good(k).eq.1) then ! draw the diffraction spot
    delx = nint(dpoints(1,k)) 
    dely = nint(dpoints(2,k)) 
    px = dpoints(1,k) - delx 
    py = dpoints(2,k) - dely 
    box = Vg(k) * exp( -((xx-px)**2+(yy-py)**2)*0.5D0 )
    detector( delx-w2:delx+w2, -dely-w2:-dely+w2 ) = box(1:w,1:w)
  end if
end do 

! save the pattern
allocate( TIFF_image(dpnl%npx, dpnl%npy) )
TIFF_filename = trim(EMsoft%generateFilePath('EMdatapathname'))//trim(dpnl%tifffile)
ma = maxval(detector)
mi = minval(detector)
TIFF_image = int(255*(detector(-dpnl%npx/2:dpnl%npx/2-1, -dpnl%npy/2:dpnl%npy/2-1)-mi)/(ma-mi))

! set up the image_t structure
im = image_t(TIFF_image)
if(im%empty()) call Message%printMessage("EMDP","failed to convert array to image")

! create the file
call im%write(trim(TIFF_filename), iostat, iomsg) ! format automatically detected from extension
if(0.ne.iostat) then
  call Message%printMessage("failed to write image to file : "//iomsg)
else
  call Message%printMessage(' projection written to '//trim(TIFF_filename))
end if


open(unit=dataunit, file='testdata.txt', status='unknown',form='formatted')
write (dataunit,"(I5)") npoints
do k=1,icnt
  if (good(k).eq.1) then 
    write (dataunit,"(2(F16.6,' '),F16.6)") dpoints(1,k), dpoints(2,k), Vg(k) 
  end if 
end do
close(dataunit, status='keep')



end associate

end subroutine DP_



end module mod_DP