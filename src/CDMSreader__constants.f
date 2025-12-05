! CDMSreader: reads transition data from the CDMS and determines the average lifetimes of the involved states
! Copyright (c) 2024-2025 Josh Forer <j.forer@posteo.net>
! Permission is hereby granted, free of charge, to any person obtaining a copy of this software and associated documentation files (the "Software"), to deal in the Software without restriction, including without limitation the rights to use, copy, modify, merge, publish, distribute, sublicense, and/or sell copies of the Software, and to permit persons to whom the Software is furnished to do so, subject to the following conditions:
! The above copyright notice and this permission notice shall be included in all copies or substantial portions of the Software.
! THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE SOFTWARE. Copyright (C) 2025 Josh Forer <j.forer@posteo.net>
! ================================================================================================================================ !
module CDMSreader__constants
  !! Contains special numbers and conversion factors
  use CDMSreader__types, only: dp

  implicit none

  private

  real(dp), parameter, public :: au2invcm  = 219474.6313710e0_dp ! -- atomic units -> inverse centimeters
  real(dp), parameter, public :: au2eV     = 27.2113834e0_dp     ! -- atomic units -> electron volts
  real(dp), parameter, public :: c_light = 299792458 ! -- speed of light in m/s
  real(dp), parameter, public :: invcm2Hz = c_light * 1e2 ! -- inverse centimeters -> Hz

! ================================================================================================================================ !
end module CDMSreader__constants
! ================================================================================================================================ !
