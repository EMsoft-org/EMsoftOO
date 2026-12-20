module mod_imageOPs

  use mod_kinds
  use mod_global

implicit none

  private
  public :: ImageRescaler

  !@brief                                 : rescale an image (craetes a single use ImageRescaler)
  !@param in  [IN   ] real(1:wIn , 1:hIn ): input image
  !@param out [INOUT] real(1:wOut, 1:hOut): locatino to write output image (scale to size of out)
  !@param dc0 [IN   ] logical             : [optional] .true. to set DC value to 0, false (or excluded) to leave unchanged
  !@note                                  : wOut/wIn must == hOut/hIn (to the nearest int)
  public :: RescaleImage 

  !@brief: a type to hold everything needed to rescale an image
  type ImageRescaler
    integer(kind=irg)             :: wIn  , hIn   ! input  image dimensions
    integer(kind=irg)             :: wOut , hOut  ! output image dimensions
    type   (c_ptr   ),allocatable :: pFwd , pRev  ! forward and reverse 2D DCT plans
    type   (c_ptr   ),allocatable :: pBuf1, pBuf2 ! c pointers for allocation of FFTW work arrays
    real   (c_double),pointer     :: pImIn  (:,:) ! fortran pointer for input  to pFwd
    real   (c_double),pointer     :: pImOut (:,:) ! fortran pointer for output of pFwd
    real   (c_double),pointer     :: pDctIn (:,:) ! fortran pointer for input  to pRev
    real   (c_double),pointer     :: pDctOut(:,:) ! fortran pointer for output of pRev
    ! fallback for FFTW implementations without multi-dimensional r2r (DCT) support (e.g., the Intel MKL
    ! FFTW3 interface, which returns a NULL plan): the DCT rescaling is linear and separable, so it can
    ! be applied as  out = Aw * in * transpose(Ah)  with two small precomputed matrices
    logical                       :: useMat = .FALSE. ! true if the matrix fallback is used instead of FFTW
    real   (kind=dbl),allocatable :: Aw(:,:)      ! (wOut, wIn) 1D rescaling operator along the first dimension
    real   (kind=dbl),allocatable :: Ah(:,:)      ! (hOut, hIn) 1D rescaling operator along the second dimension
  contains
    !@brief               : initialize an image rescaler
    !@param w [IN] integer: input image width
    !@param h [IN] integer: input image height
    !@param s [IN] real   : scale factor such that output size is rounded from s * (w, h)
    procedure :: init    => ImageRescaler_Init

    !@brief: clean up an image rescaler
    procedure :: destroy => ImageRescaler_Destroy

    !@brief: clean up resources automatically
    final     ::            ImageRescaler_Finalize ! just calls destroy w/ polymorphism

    ! this is required for overloaded 'generic' type bound procedure
    procedure ::            ImageRescaler_Rescale8, ImageRescaler_Rescale16, ImageRescaler_Rescale32, ImageRescaler_Rescale64

    !@brief                              : rescale an image (this could be modified to include a filter)
    !@param in  [IN ] real(1:wIn ,1:hIn ): image to rescale
    !@param out [OUT] real(1:wOut,1:hOut): location to write rescaled image
    !@param dc0 [IN ] logical            : [optional] .true. to set DC value to 0, false (or excluded) to leave unchanged
    !@note                               : input can be (8/16)bit int or (32/64)bit real, output will always be 64bit real
    generic   :: rescale => ImageRescaler_Rescale8, ImageRescaler_Rescale16, ImageRescaler_Rescale32, ImageRescaler_Rescale64
  end type ImageRescaler

contains
  !@brief    : rescale an image (craetes a single use ImageRescaler)
  !@param in : input image
  !@param out: locatino to write output image (scale to size of out)
  !@param dc0: true/false to make mean of rescaled image 0 / leave unchanged
  !@note     : wOut/wIn must == hOut/hIn (to the nearest int)
  subroutine RescaleImage(in, out, dc0)
  !DEC$ ATTRIBUTES DLLEXPORT :: RescaleImage
    use mod_io
  implicit none
    real   (kind=dbl     ),INTENT(IN)          :: in (1:,:)
    real   (kind=dbl     ),INTENT(INOUT)       :: out(1:,:)
    logical               ,INTENT(IN),optional :: dc0

    real   (kind=dbl     )                     :: s
    integer(kind=irg     )                     :: iIn(2), iOut(2)
    type   (ImageRescaler)                     :: scaler
    logical                                    :: zer
    type   (io_T         )                     :: Message

    ! get shape of arrays
    iIn  = shape(in )
    iOut = shape(out)

    ! check that there is a single scale factor that captures both dimensions
    s = sum(real(iOut) / real(iIn)) / 2 ! get average of x/y scale factor to rescale in to out
    if(all(iOut.ne.nint(real(iIn) * s))) then ! make sure s * iIn == iOut
      call Message%printError('RescaleImage', 'could not find single scale factor to rescale both directions')
    endif

    ! if a single scale factor works build a rescaler and apply
    call scaler%init(iIn(1), iIn(2), s)
    zer = .false.
    if(present(dc0)) zer = dc0
    call scaler%rescale(in, out, zer)

  end subroutine RescaleImage

  !@brief     : initialize an image rescaler
  !@param this: structure to clean up
  !@param w   : input image width
  !@param h   : input image height
  !@param s   : scale factor such that output size is rounded from s * (w, h)
  subroutine ImageRescaler_Init(this, w, h, s)
  !DEC$ ATTRIBUTES DLLEXPORT :: ImageRescaler_Init
    use mod_FFTW3
    use mod_io
  implicit none
    class  (ImageRescaler),INTENT(INOUT) :: this ! structure to initialize
    integer(kind=irg     ),INTENT(IN)    :: w    ! input image width
    integer(kind=irg     ),INTENT(IN)    :: h    ! image height
    real   (kind=dbl     ),INTENT(IN)    :: s    ! scale factor such that output size is rounded from s * (w, h)

    integer(kind=irg     )               :: wMax, hMax
    type   (io_T         )               :: Message

    ! clean up an existing object
    call this%destroy()
    allocate(this%pFwd )
    allocate(this%pRev )
    allocate(this%pBuf1)
    allocate(this%pBuf2)
    this%pFwd  = c_null_ptr
    this%pRev  = c_null_ptr
    this%pBuf1 = c_null_ptr
    this%pBuf2 = c_null_ptr

    ! sanity check scale factor
    if(s.le.0.D0) call Message%printError('ImageRescaler_Init', 'scale factor must be non-negative')

    ! determine rescaled size
    this%wIn  = w
    this%hIn  = h
    this%wOut = nint(s * real(w)) ! round output to nearest int
    this%hOut = nint(s * real(h)) ! round output to nearest int

    ! prevent rescale to nothing and compute work space needed
    if(this%wOut.eq.0) this%wOut = 1
    if(this%hOut.eq.0) this%hOut = 1
    wMax = max(this%wIn, this%wOut)
    hMax = max(this%hIn, this%hOut)

    ! allocate arrays
    this%pBuf1 = fftw_alloc_real(int(wMax * hMax, C_SIZE_T)) ! allocate
    this%pBuf2 = fftw_alloc_real(int(wMax * hMax, C_SIZE_T)) ! allocate

    ! pFwd transforms from buff1 -> buff2
    call c_f_pointer(this%pBuf1, this%pImIn  , [this%wIn , this%hIn ]) ! get fortran pointer
    call c_f_pointer(this%pBuf2, this%pImOut , [this%wIn , this%hIn ]) ! get fortran pointer

    ! after transforming image is cropped/padded into buff1

    ! pRev transforms from buff1 -> buff2
    call c_f_pointer(this%pBuf1, this%pDctIn , [this%wOut, this%hOut]) ! get fortran pointer
    call c_f_pointer(this%pBuf2, this%pDctOut, [this%wOut, this%hOut]) ! get fortran pointer

    ! build fft plans
    ! call FFTW_loadWisdom() ! load wisdom from file !!! this requires sphfft
    this%pFwd = fftw_plan_r2r_2d(this%hIn , this%wIn , this%pImIn , this%pImOut , FFTW_REDFT10, FFTW_REDFT10, FFTW_MEASURE)
    this%pRev = fftw_plan_r2r_2d(this%hOut, this%wOut, this%pDctIn, this%pDctOut, FFTW_REDFT01, FFTW_REDFT01, FFTW_MEASURE)
    ! call FFTW_saveWisdom() ! save any new wisdom to file !!! this requires sphfft

    ! not every FFTW3 implementation supports multi-dimensional r2r transforms; the Intel MKL FFTW3 
    ! interface returns a NULL plan for them, and executing such a plan silently does nothing.
    ! In that case we fall back to an equivalent matrix formulation of the same operation.
    this%useMat = (.not.c_associated(this%pFwd)).or.(.not.c_associated(this%pRev))
    if (this%useMat) then
      call ImageRescaler_DCTmatrix(this%wIn, this%wOut, this%Aw)
      call ImageRescaler_DCTmatrix(this%hIn, this%hOut, this%Ah)
    end if
  end subroutine ImageRescaler_Init

  !@brief   : build the 1D operator equivalent to DCT-II -> crop / zero pad -> DCT-III (FFTW REDFT10 / REDFT01)
  !@param n : input length
  !@param m : output length
  !@param A : (m, n) matrix such that out = matmul(A, in), including the 1/(2n) normalization
  subroutine ImageRescaler_DCTmatrix(n, m, A)
  !DEC$ ATTRIBUTES DLLEXPORT :: ImageRescaler_DCTmatrix
  implicit none
    integer(kind=irg),INTENT(IN)                :: n
    integer(kind=irg),INTENT(IN)                :: m
    real   (kind=dbl),INTENT(INOUT),allocatable :: A(:,:)

    integer(kind=irg)                           :: i, j, k, kmax
    real   (kind=dbl)                           :: ci(0:n-1), cj(0:m-1)

    if (allocated(A)) deallocate(A)
    allocate(A(m,n))
    A = 1.D0                 ! k = 0 term
    kmax = min(n, m) - 1     ! highest frequency that survives the crop (down scaling) or exists (up scaling)
    do k = 1, kmax
      do i = 0, n-1
        ci(i) = cos(cPi * (dble(i) + 0.5D0) * dble(k) / dble(n))
      end do
      do j = 0, m-1
        cj(j) = cos(cPi * (dble(j) + 0.5D0) * dble(k) / dble(m))
      end do
      do i = 0, n-1
        do j = 0, m-1
          A(j+1,i+1) = A(j+1,i+1) + 2.D0 * cj(j) * ci(i)
        end do
      end do
    end do
    A = A / dble(n)
  end subroutine ImageRescaler_DCTmatrix

  !@brief     : clean up an image rescaler
  !@param this: structure to clean up
  subroutine ImageRescaler_Destroy(this)
!DEC$ ATTRIBUTES DLLEXPORT :: ImageRescaler_Destroy
    use mod_FFTW3
  implicit none
    class(ImageRescaler),INTENT(INOUT) :: this ! structure to clean up

    if(allocated(this%pFwd )) then
      if(c_associated(this%pFwd )) call fftw_destroy_plan(this%pFwd ) ! free plans
      deallocate(this%pFwd )
    endif
    if(allocated(this%pRev )) then
      if(c_associated(this%pRev )) call fftw_destroy_plan(this%pRev ) ! free plans
      deallocate(this%pRev )
    endif
    if(allocated(this%pBuf1)) then
      if(c_associated(this%pBuf1)) call fftw_free        (this%pBuf1) ! free work arrays
      deallocate(this%pBuf1)
    endif
    if(allocated(this%pBuf2)) then
      if(c_associated(this%pBuf2)) call fftw_free        (this%pBuf2) ! free work arrays
      deallocate(this%pBuf2)
    endif
    if(allocated(this%Aw)) deallocate(this%Aw)
    if(allocated(this%Ah)) deallocate(this%Ah)
    this%useMat = .FALSE.
  end subroutine ImageRescaler_Destroy

  !@brief     : clean up resources automatically
  !@param this: structure to clean up
  subroutine ImageRescaler_Finalize(this)
!DEC$ ATTRIBUTES DLLEXPORT :: ImageRescaler_Finalize
    use mod_FFTW3
  implicit none
    type(ImageRescaler),INTENT(INOUT) :: this ! structure to clean up
    call this%destroy()
  end subroutine ImageRescaler_Finalize

  !@brief     : rescale whatever image is currently in the pDctIn buffer
  !@param this: structure to use for rescaling
  !@param in  : image to rescale
  !@param out : location to write rescaled image
  !@param dc0 : true/false to make mean of rescaled image 0 / leave unchanged
  subroutine ImageRescaler_Rescale(this, out, dc0)
!DEC$ ATTRIBUTES DLLEXPORT :: ImageRescaler_Rescale
    use mod_FFTW3
  implicit none
    class(ImageRescaler),INTENT(INOUT) :: this ! structure to use for rescaling
    real (kind=dbl     ),INTENT(INOUT) :: out(1:this%wOut, 1:this%hOut) ! structure to use for rescaling
    logical             ,INTENT(IN)    :: dc0

    ! matrix fallback if the FFTW implementation has no 2D DCT (see ImageRescaler_Init)
    if (this%useMat) then
      out = matmul( matmul(this%Aw, this%pImIn), transpose(this%Ah) )
      ! setting the DC coefficient to zero is the same as subtracting the mean of the input image
      if(dc0) out = out - sum(this%pImIn) / dble(this%wIn * this%hIn)
      return
    end if

    ! first compute DCT of input image
    call fftw_execute_r2r(this%pFwd, this%pImIn, this%pImOut) ! do forward transformation

    ! copy output to input of reverse transform
    ! we could also do filtering here
    if(this%wIn.lt.this%wOut.and.this%hIn.lt.this%hOut) then ! up scaling
      this%pDctIn = 0.D0 ! zero out (zero pad)
      this%pDctIn(1:this%wIn, 1:this%hIn) = this%pImOut ! copy entire dct
    else
      this%pDctIn = this%pImOut(1:this%wOut, 1:this%hOut) ! copy entire dct
    endif

    ! zero out dc value if needed
    if(dc0) this%pDctIn(1,1) = 0.D0

    ! do inverse DCT
    call fftw_execute_r2r(this%pRev, this%pDctIn, this%pDctOut)
    out = this%pDctOut / (this%wIn * this%hIn * 4) ! copy out of fftw allocated array and normalize

  end subroutine ImageRescaler_Rescale

  !@brief     : rescale an image (this could be modified to include a filter)
  !@param this: structure to use for rescaling
  !@param in  : 8 bit int image to rescale
  !@param out : location to write rescaled image
  !@param dc0 : true/false to make mean of rescaled image 0 / leave unchanged
  subroutine ImageRescaler_Rescale8(this, in, out, dc0)
!DEC$ ATTRIBUTES DLLEXPORT :: ImageRescaler_Rescale8
  implicit none
    class  (ImageRescaler),INTENT(INOUT)       :: this ! structure to use for rescaling
    integer(kind=1       ),INTENT(IN)          :: in (1:this%wIn , 1:this%hIn ) ! structure to use for rescaling
    real   (kind=dbl     ),INTENT(INOUT)       :: out(1:this%wOut, 1:this%hOut) ! structure to use for rescaling
    logical               ,INTENT(IN),optional :: dc0
    logical                                    :: zer
    zer = .false.
    if(present(dc0)) zer = dc0
    this%pImIn = in ! copy input to fftw allocated array
    call ImageRescaler_Rescale(this, out, zer) ! do rescaling
  end subroutine ImageRescaler_Rescale8

  !@brief     : rescale an image (this could be modified to include a filter)
  !@param this: structure to use for rescaling
  !@param in  : 16 bit int image to rescale
  !@param out : location to write rescaled image
  !@param dc0 : true/false to make mean of rescaled image 0 / leave unchanged
  subroutine ImageRescaler_Rescale16(this, in, out, dc0)
!DEC$ ATTRIBUTES DLLEXPORT :: ImageRescaler_Rescale16
  implicit none
    class  (ImageRescaler),INTENT(INOUT)       :: this ! structure to use for rescaling
    integer(kind=2       ),INTENT(IN)          :: in (1:this%wIn , 1:this%hIn ) ! structure to use for rescaling
    real   (kind=dbl     ),INTENT(INOUT)       :: out(1:this%wOut, 1:this%hOut) ! structure to use for rescaling
    logical               ,INTENT(IN),optional :: dc0
    logical                                    :: zer
    zer = .false.
    if(present(dc0)) zer = dc0
    this%pImIn = in ! copy input to fftw allocated array
    call ImageRescaler_Rescale(this, out, zer) ! do rescaling
  end subroutine ImageRescaler_Rescale16

  !@brief     : rescale an image (this could be modified to include a filter)
  !@param this: structure to use for rescaling
  !@param in  : 32 bit real image to rescale
  !@param out : location to write rescaled image
  !@param dc0 : true/false to make mean of rescaled image 0 / leave unchanged
  subroutine ImageRescaler_Rescale32(this, in, out, dc0)
!DEC$ ATTRIBUTES DLLEXPORT :: ImageRescaler_Rescale32
  implicit none
    class(ImageRescaler),INTENT(INOUT)       :: this ! structure to use for rescaling
    real (kind=sgl     ),INTENT(IN)          :: in (1:this%wIn , 1:this%hIn ) ! structure to use for rescaling
    real (kind=dbl     ),INTENT(INOUT)       :: out(1:this%wOut, 1:this%hOut) ! structure to use for rescaling
    logical             ,INTENT(IN),optional :: dc0
    logical                                  :: zer
    zer = .false.
    if(present(dc0)) zer = dc0
    this%pImIn = in ! copy input to fftw allocated array
    call ImageRescaler_Rescale(this, out, zer) ! do rescaling
  end subroutine ImageRescaler_Rescale32

  !@brief     : rescale an image (this could be modified to include a filter)
  !@param this: structure to use for rescaling
  !@param in  : 64 bit real image to rescale
  !@param out : location to write rescaled image
  !@param dc0 : true/false to make mean of rescaled image 0 / leave unchanged
  subroutine ImageRescaler_Rescale64(this, in, out, dc0)
!DEC$ ATTRIBUTES DLLEXPORT :: ImageRescaler_Rescale64
  implicit none
    class(ImageRescaler),INTENT(INOUT)       :: this ! structure to use for rescaling
    real (kind=dbl     ),INTENT(IN)          :: in (1:this%wIn , 1:this%hIn ) ! structure to use for rescaling
    real (kind=dbl     ),INTENT(INOUT)       :: out(1:this%wOut, 1:this%hOut) ! structure to use for rescaling
    logical             ,INTENT(IN),optional :: dc0
    logical                                  :: zer
    zer = .false.
    if(present(dc0)) zer = dc0
    this%pImIn = in ! copy input to fftw allocated array
    call ImageRescaler_Rescale(this, out, zer) ! do rescaling
  end subroutine ImageRescaler_Rescale64

end module mod_imageOPs
