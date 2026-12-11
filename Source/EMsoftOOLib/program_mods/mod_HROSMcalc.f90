! ###################################################################
! Copyright (c) 2013-2026, Marc De Graef Research Group/Carnegie Mellon University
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

module mod_HROSMcalc
  !! author: JW
  !! version: 1.0
  !! date: 12/10/26
  !!
  !! class definition for the EMHROSMcalc program: modeled HR-OSM from refined orientations

use mod_kinds
use mod_global

IMPLICIT NONE

! namelist for the EMHROSMcalc program
type, public :: HROSMcalcNameListType
  real(kind=sgl)          :: misorang    ! [deg] misorientation ball radius (omega_c)
  integer(kind=irg)       :: nsamples    ! sampling points along the ball semi-edge (N)
  integer(kind=irg)       :: nosm        ! number of top matches (n)
  real(kind=sgl)          :: listradius  ! [deg] list radius r; used when positive
  character(fnlen)        :: dpfile      ! input dot product file
  character(fnlen)        :: outfile     ! output HDF5 file
  character(fnlen)        :: tiffname    ! output tiff file
end type HROSMcalcNameListType

! class definition
type, public :: HROSMcalc_T
private
  character(fnlen)             :: nmldeffile = 'EMHROSMcalc.nml'
  type(HROSMcalcNameListType)  :: nml

contains
private
  procedure, pass(self) :: readNameList_
  procedure, pass(self) :: writeHDFNameList_
  procedure, pass(self) :: HROSMcalc_

  generic, public :: readNameList => readNameList_
  generic, public :: writeHDFNameList => writeHDFNameList_
  generic, public :: HROSMcalc => HROSMcalc_

end type HROSMcalc_T

! the constructor routine for this class
interface HROSMcalc_T
  module procedure HROSMcalc_constructor
end interface HROSMcalc_T

contains

!--------------------------------------------------------------------------
type(HROSMcalc_T) function HROSMcalc_constructor( nmlfile ) result(HROSMcalc)
!DEC$ ATTRIBUTES DLLEXPORT :: HROSMcalc_constructor
!! constructor for the HROSMcalc_T Class; reads the name list

IMPLICIT NONE

character(fnlen), OPTIONAL   :: nmlfile

call HROSMcalc%readNameList(nmlfile)

end function HROSMcalc_constructor

!--------------------------------------------------------------------------
subroutine readNameList_(self, nmlfile, initonly)
!DEC$ ATTRIBUTES DLLEXPORT :: readNameList_
!! read the namelist from an nml file for the HROSMcalc_T Class

use mod_io

IMPLICIT NONE

class(HROSMcalc_T), INTENT(INOUT)   :: self
character(fnlen),INTENT(IN)         :: nmlfile
 !! full path to namelist file
logical,OPTIONAL,INTENT(IN)         :: initonly
 !! fill in the default values only; do not read the file

type(IO_T)                          :: Message
logical                             :: skipread = .FALSE.

real(kind=sgl)                      :: misorang
integer(kind=irg)                   :: nsamples
integer(kind=irg)                   :: nosm
real(kind=sgl)                      :: listradius
character(fnlen)                    :: dpfile
character(fnlen)                    :: outfile
character(fnlen)                    :: tiffname

! define the IO namelist to facilitate passing variables to the program.
namelist / HROSMcalcdata / misorang, nsamples, nosm, listradius, dpfile, outfile, tiffname

! set the input parameters to default values
misorang = 5.0
nsamples = 20
nosm = 20
listradius = -1.0
dpfile = 'undefined'
outfile = 'undefined'
tiffname = 'undefined'

if (present(initonly)) then
  if (initonly) skipread = .TRUE.
end if

if (.not.skipread) then
! read the namelist file
  open(UNIT=dataunit,FILE=trim(nmlfile),DELIM='apostrophe',STATUS='old')
  read(UNIT=dataunit,NML=HROSMcalcdata)
  close(UNIT=dataunit,STATUS='keep')

! check for required entries
  if (trim(dpfile).eq.'undefined') then
    call Message%printError('readNameList:',' dot product file name is undefined in '//nmlfile)
  end if

  if (trim(outfile).eq.'undefined') then
    call Message%printError('readNameList:',' output HDF5 file name is undefined in '//nmlfile)
  end if

  if (trim(tiffname).eq.'undefined') then
    call Message%printError('readNameList:',' output tiff file name is undefined in '//nmlfile)
  end if

  if ( (nosm.lt.1).or.(nsamples.lt.1) ) then
    call Message%printError('readNameList:',' nosm and nsamples must be positive in '//nmlfile)
  end if
end if

self%nml%misorang = misorang
self%nml%nsamples = nsamples
self%nml%nosm = nosm
self%nml%listradius = listradius
self%nml%dpfile = dpfile
self%nml%outfile = outfile
self%nml%tiffname = tiffname

end subroutine readNameList_


!--------------------------------------------------------------------------
recursive subroutine writeHDFNameList_(self, HDF, HDFnames)
!DEC$ ATTRIBUTES DLLEXPORT :: writeHDFNameList_
!! write namelist to HDF file

use mod_HDFsupport
use mod_HDFnames
use stringconstants
use ISO_C_BINDING

IMPLICIT NONE

class(HROSMcalc_T), INTENT(INOUT)       :: self
type(HDF_T), INTENT(INOUT)              :: HDF
type(HDFnames_T), INTENT(INOUT)         :: HDFnames

integer(kind=irg),parameter             :: n_int = 2, n_real = 2
integer(kind=irg)                       :: hdferr, io_int(n_int)
real(kind=sgl)                          :: io_real(n_real)
character(20)                           :: intlist(n_int), reallist(n_real)
character(fnlen)                        :: dataset
character(fnlen,kind=c_char)            :: line2(1)

associate( enl => self%nml )

! create the group for this namelist
hdferr = HDF%createGroup(HDFnames%get_NMLlist())

! write all the single integers
io_int = (/ enl%nsamples, enl%nosm /)
intlist(1) = 'nsamples'
intlist(2) = 'nosm'
call HDF%writeNMLintegers(io_int, intlist, n_int)

! write all the single reals
io_real = (/ enl%misorang, enl%listradius /)
reallist(1) = 'misorang'
reallist(2) = 'listradius'
call HDF%writeNMLreals(io_real, reallist, n_real)

! write all the strings
dataset = 'dpfile'
line2(1) = trim(enl%dpfile)
hdferr = HDF%writeDatasetStringArray(dataset, line2, 1)
if (hdferr.ne.0) call HDF%error_check('writeHDFNameList: unable to create dpfile dataset', hdferr)

dataset = 'outfile'
line2(1) = trim(enl%outfile)
hdferr = HDF%writeDatasetStringArray(dataset, line2, 1)
if (hdferr.ne.0) call HDF%error_check('writeHDFNameList: unable to create outfile dataset', hdferr)

dataset = 'tiffname'
line2(1) = trim(enl%tiffname)
hdferr = HDF%writeDatasetStringArray(dataset, line2, 1)
if (hdferr.ne.0) call HDF%error_check('writeHDFNameList: unable to create tiffname dataset', hdferr)

! and pop this group off the stack
call HDF%pop()

end associate

end subroutine writeHDFNameList_

!--------------------------------------------------------------------------
recursive function pairAngle(qa, qb, Pm, nsym) result(theta)
!DEC$ ATTRIBUTES DLLEXPORT :: pairAngle
!! disorientation angle [radians] between two orientations given as unit quaternions

use mod_quaternions

IMPLICIT NONE

real(kind=dbl), INTENT(IN)              :: qa(4)
real(kind=dbl), INTENT(IN)              :: qb(4)
type(QuaternionArray_T), INTENT(INOUT)  :: Pm
integer(kind=irg), INTENT(IN)           :: nsym
real(kind=dbl)                          :: theta

type(Quaternion_T)                      :: q1, q2, delta, p
real(kind=dbl)                          :: x(4), a
integer(kind=irg)                       :: k

q1 = Quaternion_T( qd = qa )
q2 = Quaternion_T( qd = qb )
delta = q1 * conjg(q2)

theta = cPi
do k=1,nsym
  p = Pm%getQuatfromArray(k) * delta
  x = p%get_quatd()
! atan2 keeps its accuracy for very small angles, where acos does not
  a = 2.D0 * atan2( sqrt(sum(x(2:4)*x(2:4))), abs(x(1)) )
  if (a.lt.theta) theta = a
end do

end function pairAngle

!--------------------------------------------------------------------------
recursive function sharedFraction(theta, r) result(f)
!DEC$ ATTRIBUTES DLLEXPORT :: sharedFraction
!! fraction of top matches shared by two points a disorientation theta apart,
!! for lists of radius r (overlap of two spheres); theta and r in the same units

IMPLICIT NONE

real(kind=dbl), INTENT(IN)    :: theta
real(kind=dbl), INTENT(IN)    :: r
real(kind=dbl)                :: f

real(kind=dbl)                :: x

x = theta / r
if (x.lt.2.D0) then
  f = 1.D0 - 0.75D0 * x + x**3 / 16.D0
else
  f = 0.D0
end if

end function sharedFraction

!--------------------------------------------------------------------------
subroutine HROSMcalc_(self, EMsoft, progname)
!DEC$ ATTRIBUTES DLLEXPORT :: HROSMcalc_
!! compute the modeled HR-OSM from the refined orientations in a dot product file

use mod_EMsoft
use mod_io
use HDF5
use mod_HDFsupport
use mod_HDFnames
use mod_DIfiles
use mod_quaternions
use mod_rotations
use mod_timing
use mod_image
use stringconstants
use ISO_C_BINDING
use, intrinsic :: iso_fortran_env

IMPLICIT NONE

class(HROSMcalc_T), INTENT(INOUT)    :: self
type(EMsoft_T), INTENT(INOUT)        :: EMsoft
character(fnlen), INTENT(INOUT)      :: progname

type(HDF_T)                          :: HDF
type(HDFnames_T)                     :: HDFnames
type(IO_T)                           :: Message
type(DIfile_T)                       :: DIFT
type(DictionaryIndexingNameListType) :: dinl
type(QuaternionArray_T)              :: Pm, dummy
type(e_T)                            :: eu
type(q_T)                            :: qu
type(Timing_T)                       :: timer

character(fnlen)                     :: DIfile, dataname, datagroupname, dataset, TIFF_filename
character(11)                        :: dstr
character(15)                        :: tstrb, tstre
integer(kind=irg)                    :: hdferr, io_int(2), wd, ht, nt, nsym, ic, ir, i1, i2
real(kind=sgl)                       :: io_real(3)
real(kind=dbl)                       :: r, theta, f
real(kind=dbl), allocatable          :: qd(:,:), sumf(:,:)
integer(kind=irg), allocatable       :: cnt(:,:), gray(:,:)
real(kind=sgl), allocatable          :: HROSMmap(:,:), thetaRight(:,:), thetaDown(:,:)
logical                              :: f_exists

! declare variables for use in object oriented image module
integer                              :: iostat
character(len=128)                   :: iomsg
type(image_t)                        :: im
integer(int8), allocatable           :: TIFF_image(:,:)

! we need double precision rotations to resolve very small disorientations
call setRotationPrecision('d')

associate( nml => self%nml )

timer = Timing_T()
tstrb = timer%getTimeString()

! 1. read the dot product file, including the refined orientations
call openFortranHDFInterface()
HDF = HDF_T()
HDFnames = HDFnames_T()

call HDFnames%set_NMLfiles(SC_NMLfiles)
call HDFnames%set_NMLfilename(SC_DictionaryIndexingNML)
call HDFnames%set_NMLparameters(SC_NMLparameters)
call HDFnames%set_NMLlist(SC_DictionaryIndexingNameListType)

DIfile = trim(EMsoft%generateFilePath('EMdatapathname'))//trim(nml%dpfile)
call DIFT%readDotProductFile(EMsoft, HDF, HDFnames, DIfile, hdferr, &
                             getRefinedEulerAngles = .TRUE.)

if (.not.allocated(DIFT%DIDT%RefinedEulerAngles)) then
  call Message%printError('HROSMcalc','no refined orientations in '//trim(DIfile)//'; run EMFitOrientation first')
end if

dinl = DIFT%getNameList()

! 2. map dimensions
if (sum(dinl%ROI).ne.0) then
  wd = dinl%ROI(3)
  ht = dinl%ROI(4)
else
  wd = dinl%ipf_wd
  ht = dinl%ipf_ht
end if
nt = size(DIFT%DIDT%RefinedEulerAngles, 2)

io_int = (/ wd, ht /)
call Message%WriteValue(' Map size (width, height) : ', io_int, 2)
if (wd*ht.ne.nt) then
  call Message%printError('HROSMcalc','map size does not match the number of refined orientations')
end if

! 3. list radius r [radians]
if (nml%listradius.gt.0.0) then
  r = dble(nml%listradius)
else
  r = dble(nml%misorang) * dble(nml%nosm)**(1.D0/3.D0) / dble(2*nml%nsamples+1)
end if
io_real(1) = sngl(r)
call Message%WriteValue(' List radius r [degrees]  : ', io_real, 1)
r = r * dtor

! 4. symmetry operators and unit quaternions for all orientations
call dummy%QSym_Init(DIFT%DIDT%pgnum, Pm)
nsym = Pm%getQnumber()

allocate( qd(4,nt) )
do i1=1,nt
  eu = e_T( edinp = dble(DIFT%DIDT%RefinedEulerAngles(1:3,i1)) )
  qu = eu%eq()
  qd(1:4,i1) = qu%q_copyd()
end do

! 5. disorientation of each point with its right and lower neighbors;
!    each neighbor pair is visited once and counted for both of its points
allocate( sumf(wd,ht), cnt(wd,ht), thetaRight(wd,ht), thetaDown(wd,ht) )
sumf = 0.D0
cnt = 0
thetaRight = 0.0
thetaDown = 0.0

do ir=1,ht
  do ic=1,wd
    i1 = (ir-1)*wd + ic
    if (ic.lt.wd) then
      i2 = i1 + 1
      theta = pairAngle(qd(1:4,i1), qd(1:4,i2), Pm, nsym)
      f = sharedFraction(theta, r)
      thetaRight(ic,ir) = sngl(theta*rtod)
      sumf(ic,ir) = sumf(ic,ir) + f
      sumf(ic+1,ir) = sumf(ic+1,ir) + f
      cnt(ic,ir) = cnt(ic,ir) + 1
      cnt(ic+1,ir) = cnt(ic+1,ir) + 1
    end if
    if (ir.lt.ht) then
      i2 = i1 + wd
      theta = pairAngle(qd(1:4,i1), qd(1:4,i2), Pm, nsym)
      f = sharedFraction(theta, r)
      thetaDown(ic,ir) = sngl(theta*rtod)
      sumf(ic,ir) = sumf(ic,ir) + f
      sumf(ic,ir+1) = sumf(ic,ir+1) + f
      cnt(ic,ir) = cnt(ic,ir) + 1
      cnt(ic,ir+1) = cnt(ic,ir+1) + 1
    end if
  end do
end do

! 6. modeled HR-OSM: n times the mean shared fraction over the neighbors of each point
allocate( HROSMmap(wd,ht) )
HROSMmap = 0.0
where (cnt.gt.0) HROSMmap = sngl( dble(nml%nosm) * sumf / dble(cnt) )

io_real = (/ minval(HROSMmap), maxval(HROSMmap), sum(HROSMmap)/float(nt) /)
call Message%WriteValue(' Modeled HR-OSM (min, max, mean) : ', io_real, 3)

timer = Timing_T()
dstr = timer%getDateString()
tstre = timer%getTimeString()

! 7. write the results to a new HDF5 file; an existing file is deleted first
dataname = trim(EMsoft%generateFilePath('EMdatapathname'))//trim(nml%outfile)
inquire(file=trim(dataname), exist=f_exists)
if (f_exists) then
  open(unit=dataunit, file=trim(dataname), status='old',form='unformatted')
  close(unit=dataunit, status='delete')
end if

call HDFnames%set_ProgramData(SC_HROSMcalc)
call HDFnames%set_NMLlist(SC_HROSMcalcNameList)
call HDFnames%set_NMLfilename(SC_HROSMcalcNML)

hdferr = HDF%createFile(dataname)

! write the EMheader to the file
datagroupname = trim(HDFnames%get_ProgramData())
call HDF%writeEMheader(EMsoft, dstr, tstrb, tstre, progname, datagroupname)

! the namelist file, as text
hdferr = HDF%createGroup(HDFnames%get_NMLfiles())
dataset = trim(HDFnames%get_NMLfilename())
hdferr = HDF%writeDatasetTextFile(dataset, EMsoft%nmldeffile)
call HDF%pop()

! the namelist parameters
hdferr = HDF%createGroup(HDFnames%get_NMLparameters())
call self%writeHDFNameList(HDF, HDFnames)
call HDF%pop()

! the data
hdferr = HDF%createGroup(HDFnames%get_EMData())
hdferr = HDF%createGroup(datagroupname)

dataset = 'modeledHROSM'
hdferr = HDF%writeDatasetFloatArray(dataset, HROSMmap, wd, ht)

dataset = 'listradius'
hdferr = HDF%writeDatasetFloat(dataset, sngl(r*rtod))

dataset = 'thetaRight'
hdferr = HDF%writeDatasetFloatArray(dataset, thetaRight, wd, ht)

dataset = 'thetaDown'
hdferr = HDF%writeDatasetFloatArray(dataset, thetaDown, wd, ht)

call HDF%popall()
call closeFortranHDFInterface()

call Message%printMessage(' Results written to '//trim(dataname))

! 8. write the map as a tiff file, on a fixed gray scale from 0 (black) to nosm (white)
!    the image module reads the 8-bit integers as unsigned values, so that gray
!    levels 128 to 255 must be stored as -128 to -1
allocate( gray(wd,ht), TIFF_image(wd,ht) )
gray = int( 255.0 * HROSMmap / float(nml%nosm) )
where (gray.gt.127) gray = gray - 256
TIFF_image = int( gray, int8 )

im = image_t(TIFF_image)
if (im%empty()) call Message%printMessage("EMHROSMcalc: failed to convert array to image")

TIFF_filename = trim(EMsoft%generateFilePath('EMdatapathname'))//trim(nml%tiffname)
call im%write(trim(TIFF_filename), iostat, iomsg) ! format automatically detected from extension
if (0.ne.iostat) then
  call Message%printMessage(' failed to write map to file : '//iomsg)
else
  call Message%printMessage(' Modeled HR-OSM map written to '//trim(TIFF_filename))
end if

end associate

end subroutine HROSMcalc_

end module mod_HROSMcalc
