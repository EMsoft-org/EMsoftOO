! ###################################################################
! Copyright (c) 2016-2026, Marc De Graef Research Group/Carnegie Mellon University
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

module MODLambertTest
  !! version: 1.0
  !! date: 12/28/26
  !!
  !! perform a series of unit tests on the hexagonal grid routines in the mod_Lambert module
  !!
  !! - LambertSphereToHex must be the inverse of LambertHexToSphere
  !! - LambertHexToSquare must conserve the 6/mmm and 3m symmetry of a function that is
  !!   sampled on the hexagonal grid, and must reproduce that function on the square grid

contains

subroutine MODLambertExecuteTest(res) &
           bind(c, name='MODLambertExecuteTest')    ! this routine is callable from a C/C++ program
!DEC$ ATTRIBUTES DLLEXPORT :: MODLambertExecuteTest

use,INTRINSIC :: ISO_C_BINDING
use mod_kinds
use mod_global
use mod_Lambert

IMPLICIT NONE

integer(C_INT32_T),INTENT(OUT)  :: res

integer(kind=irg),parameter     :: npx = 100
type(Lambert_T)                 :: L
real(kind=sgl),allocatable      :: mNH(:,:,:), mSH(:,:,:), eNH(:,:,:), eSH(:,:,:)
real(kind=dbl)                  :: xyz(3), xy(2)
real(kind=sgl)                  :: sd
integer(kind=irg)               :: i, j, k, ierr, nrot

! initialize the error identifier to zero (should remain zero upon successful exit)
res = 0

allocate( mNH(-npx:npx,-npx:npx,2), mSH(-npx:npx,-npx:npx,2) )
allocate( eNH(-npx:npx,-npx:npx,2), eSH(-npx:npx,-npx:npx,2) )

! sample a function with 6/mmm symmetry (k=1) and one with 3m symmetry (k=2) on the hexagonal grid;
! as in the master pattern programs, points on the equator are only stored in the Northern hemisphere;
! array elements outside the hexagon get a large value since they must not contribute to the result
mNH = 1.0E6
mSH = 1.0E6
do i=-npx,npx
  do j=-npx,npx
    if (abs(i-j).gt.npx) CYCLE
    L = Lambert_T( xyd = (/ dble(i), dble(j) /) / dble(npx) )
    ierr = L%LambertHexToSphere(xyz)

    L = Lambert_T( xyzd = xyz )
    ierr = L%LambertSphereToHex(xy)
    if (maxval(abs(xy*dble(npx) - (/ dble(i), dble(j) /))).gt.1.D-6) then
      res = 1
      write (*,"('LambertHexToSphere - LambertSphereToHex round trip test failed ',2I6)") i, j
      return
    end if

    do k=1,2
      nrot = 9 - 3*k
      mNH(i,j,k) = symfunc(xyz, nrot)
      if (maxval(abs((/ i, j, i-j /))).lt.npx) then
        mSH(i,j,k) = symfunc((/ xyz(1), xyz(2), -xyz(3) /), nrot)
      else
        mSH(i,j,k) = 0.0
      end if
    end do
  end do
end do

! exact values on the square grid
do i=-npx,npx
  do j=-npx,npx
    L = Lambert_T( xyd = (/ dble(i), dble(j) /) / dble(npx) )
    ierr = L%LambertSquareToSphere(xyz)
    do k=1,2
      nrot = 9 - 3*k
      eNH(i,j,k) = symfunc(xyz, nrot)
      eSH(i,j,k) = symfunc((/ xyz(1), xyz(2), -xyz(3) /), nrot)
    end do
  end do
end do

call LambertHexToSquare(npx, 2, mNH, mSH)

do k=1,2
! standard deviation of the exact pattern, used to normalize all differences
  sd = sqrt( sum( (eNH(:,:,k)-sum(eNH(:,:,k))/size(eNH(:,:,k)))**2 ) / size(eNH(:,:,k)) )

! both functions have a mirror plane normal to x
  if (maxval(abs( mNH(:,:,k) - mNH(npx:-npx:-1,:,k) )).gt.1.0E-4*sd) then
    res = 10*k+1
    write (*,"('mirror symmetry test failed; pattern ',I2)") k
    return
  end if
  if (maxval(abs( mSH(:,:,k) - mSH(npx:-npx:-1,:,k) )).gt.1.0E-4*sd) then
    res = 10*k+2
    write (*,"('Southern hemisphere mirror symmetry test failed; pattern ',I2)") k
    return
  end if

! compare with the exact values, including the points next to the equator
  if (maxval(abs( mNH(:,:,k) - eNH(:,:,k) )).gt.0.1*sd) then
    res = 10*k+3
    write (*,"('interpolation accuracy test failed; pattern ',I2)") k
    return
  end if
  if (maxval(abs( mSH(:,:,k) - eSH(:,:,k) )).gt.0.1*sd) then
    res = 10*k+4
    write (*,"('Southern hemisphere interpolation accuracy test failed; pattern ',I2)") k
    return
  end if
end do

! the 6/mmm function also has a mirror plane normal to y and an equatorial mirror plane
sd = sqrt( sum( (eNH(:,:,1)-sum(eNH(:,:,1))/size(eNH(:,:,1)))**2 ) / size(eNH(:,:,1)) )
if (maxval(abs( mNH(:,:,1) - mNH(:,npx:-npx:-1,1) )).gt.1.0E-4*sd) then
  res = 31
  write (*,"('6/mmm symmetry test failed ')")
  return
end if
if (maxval(abs( mNH(:,:,1) - mSH(:,:,1) )).gt.1.0E-4*sd) then
  res = 32
  write (*,"('6/mmm equatorial symmetry test failed ')")
  return
end if

contains

  recursive function symfunc(xyz, nrot) result(f)
    !! band-like test function with symmetry 6/mmm (nrot=6) or 3m (nrot=3, mirror plane normal to x)

  IMPLICIT NONE

  real(kind=dbl),INTENT(IN)     :: xyz(3)
  integer(kind=irg),INTENT(IN)  :: nrot
  real(kind=sgl)                :: f

  real(kind=dbl),parameter      :: b(3,3) = reshape( (/ 0.80D0, 0.00D0, 0.60D0, &
                                                        0.36D0, 0.48D0, 0.80D0, &
                                                        0.00D0, 0.60D0, 0.80D0 /), (/3,3/) )
  real(kind=dbl)                :: a, v(3), s
  integer(kind=irg)             :: ir, im, ib

  s = 0.D0
  do ir=0,nrot-1
    a = 2.D0*cPi*dble(ir)/dble(nrot)
    do im=-1,1,2
      v = (/ dble(im)*xyz(1), xyz(2), xyz(3) /)
      v = (/ cos(a)*v(1)-sin(a)*v(2), sin(a)*v(1)+cos(a)*v(2), v(3) /)
      if (nrot.eq.6) v(3) = abs(v(3))
      do ib=1,3
        s = s + exp( -(dot_product(v,b(:,ib))/0.15D0)**2 ) + 0.5D0*exp( 4.D0*(dot_product(v,b(:,ib))-1.D0) )
      end do
    end do
  end do
  f = sngl(s/dble(2*nrot))

  end function symfunc

end subroutine MODLambertExecuteTest

end module MODLambertTest
