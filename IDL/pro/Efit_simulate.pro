;
; Copyright (c) 2013-2025, Marc De Graef Research Group/Carnegie Mellon University
; All rights reserved.
;
; Redistribution and use in source and binary forms, with or without modification, are 
; permitted provided that the following conditions are met:
;
;     - Redistributions of source code must retain the above copyright notice, this list 
;        of conditions and the following disclaimer.
;     - Redistributions in binary form must reproduce the above copyright notice, this 
;        list of conditions and the following disclaimer in the documentation and/or 
;        other materials provided with the distribution.
;     - Neither the names of Marc De Graef, Carnegie Mellon University nor the names 
;        of its contributors may be used to endorse or promote products derived from 
;        this software without specific prior written permission.
;
; THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS" 
; AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE 
; IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE 
; ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE 
; LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL 
; DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR 
; SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER 
; CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, 
; OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE 
; USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
; ###################################################################
;--------------------------------------------------------------------------
; EMsoft:Efit_simulate.pro
;--------------------------------------------------------------------------
;
; PROGRAM: Efit_simulate.pro
;
;> @author Marc De Graef, Carnegie Mellon University
;
;> @brief compute a single EBSD pattern by calling getEBSDPatternsWrapper in the EMsoft library
;
;> @param xpc, ypc pattern center [pixels]
;> @param L scintillator distance [micron]
;> @param omega sample omega angle [degrees]
;> @param theta detector tilt angle [degrees]
;> @param quats orientation quaternion (4 elements)
;> @return simulated pattern (detnumsx x detnumsy), already flipped vertically for display
;
;> @date 12/04/26 MDG 1.0 extracted from Efit_update.pro
;> @date 12/07/26 MDG 2.0 EMsoftOO 6.0 library
;--------------------------------------------------------------------------
function Efit_simulate, xpc, ypc, L, omega, theta, quats
;
;------------------------------------------------------------
; common blocks
common Efit_data_common, Efitdata
common EBSD_EMsoft, MCxtalname, MCmode, nsx, nsy, EkeV, Ehistmin, Ebinsize, depthmax, depthstep, MCsig, MComega, $
                    numEbins, numzbins, accum_e, accum_z, Masterenergyfile, npx, npy, nnE, numset, mLPNH, mLPSH, Masterxtalname, expEBSDpattern, EBSDpattern
common getenv_common, librarylocation

; EMsoftOO 6.0 interface: ipar and fpar have 80 elements (wraparraysize in mod_global.f90), all 
; integers are 32 bit, and accum_e must be a 32 bit integer array (EMsoft 5.0 used 64 bit integers 
; and floats); see mod_wrappers.f90 and mod_SEMwrappers.f90 for the parameter lists.
ipar = lonarr(80)
ipar[0]  = long(nsx)                 ; Monte Carlo semi-edge length
ipar[8]  = long(numset)
ipar[11] = long(numEbins)
ipar[16] = long(npx)                 ; master pattern semi-edge length
ipar[18] = long(Efitdata.detnumsx)
ipar[19] = long(Efitdata.detnumsy)
ipar[20] = 1L                        ; number of orientations
ipar[21] = 0L                        ; binning exponent (no binning)
ipar[22] = long(Efitdata.detnumsx)   ; binned pattern dimensions
ipar[23] = long(Efitdata.detnumsy)
ipar[24] = 0L                        ; orientations are quaternions
ipar[25] = 0L                        ; recompute the detector arrays

; getEBSDPatternsWrapper still uses the EMsoft 5.0 positions for the shapes of its array pointers;
; these elements are not used for anything else, so fill them in to keep the shapes valid
ipar[1] = long(Efitdata.detnumsx)
ipar[2] = long(Efitdata.detnumsy)
ipar[3] = long(numEbins)
ipar[4] = long(nsx)
ipar[5] = long(npx)
ipar[6] = long(numset)
ipar[7] = 1L

; real parameters
fpar = fltarr(80)
fpar[0]  = Efitdata.detMCsig
fpar[1]  = omega
fpar[14] = xpc
fpar[15] = ypc
fpar[16] = Efitdata.detdelta
fpar[17] = theta
fpar[18] = L
fpar[19] = Efitdata.detbeamcurrent
fpar[20] = Efitdata.detdwelltime
fpar[21] = -1.0                      ; no gamma correction in the library (see Efit_preprocess)

q = reform(float(reform(quats,4)),4,1)
pattern = fltarr(Efitdata.detnumsx,Efitdata.detnumsy)

case !version.os of
  'darwin': libname = '/libEMsoftOOLib.dylib'
  'linux' : libname = '/libEMsoftOOLib.so'
  else    : libname = '/EMsoftOOLib.dll'
endcase

res = call_external(librarylocation+libname, 'getEBSDPatternsWrapper', $
                    ipar, fpar, pattern, q, long(accum_e), mLPNH, mLPSH, /F_VALUE, /VERBOSE, /SHOW_ALL_OUTPUT)

; IDL puts the image origin in the lower left corner, hence the vertical flip
return, reverse(reform(pattern,Efitdata.detnumsx,Efitdata.detnumsy), 2)
end
