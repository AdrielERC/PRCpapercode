import mpmath as mp

#####################################################################################################3333

def dNdT_particles( t, x, b):

    mB = mp.sqrt(b + 1)
    z = mp.exp(x/t - mB/t)
    polylog_1_2 = mp.polylog(1/2, z).real
    polylog_m_1_2 = mp.polylog(-1/2, z).real
    
    _0 = mp.sqrt(2)*b*(b + 1)**(1/4)*(t*polylog_1_2 - 2*(x - mB)*polylog_m_1_2)/(8*mp.pi**(3/2)*t**(3/2))

    def _n(n):
        gn = mp.exp(b*n/(t*mB))
        return mp.sqrt(2)*b*(2*b*n*mp.exp(n*(x*mB - 1)/(t*mB)) + 2*n*(1 - gn)*mB*(x - mB)*z**n - t*(1 - gn)*mB*z**n)/(8*mp.pi**(3/2)*mp.sqrt(n)*t**(3/2)*(1 - gn)**2*(b + 1)**(1/4))

    return _0 + mp.nsum(_n , [1, mp.inf], steps = [10, 2])


def dNdX_particles( t, x, b):
    mB = mp.sqrt(1 + b)
    z = mp.exp( (x - mB) / t)
    fac = b / mp.sqrt(t) / (2 * mp.pi) ** (3/2)  * mp.sqrt(mB)
    g = mp.exp(b / (t * mB))
    

    def f(n):
        return z ** n * mp.sqrt(n) / (g**n -1)
    
    return fac * ( mp.polylog(-1/2, z).real + mp.nsum(f, [1, mp.inf], steps = [10, 2]) )



def dNdX(t, x, b):
    return dNdX_particles(t, x, b) + dNdX_particles(t, - x, b)

def dNdT(t, x, b):
    return dNdT_particles(t, x, b) - dNdT_particles(t,- x, b) 


####################################################################################################3



def dEdX_particles( t,x,b):
    mB = mp.sqrt(b + 1)
    z = mp.exp(x/t - mB/t)
    polylog_1_2 = mp.polylog(1/2, z).real
    polylog_m_1_2 = mp.polylog(-1/2, z).real
    _0 = mp.sqrt(2)*b*(b + 1)**(1/4)*(t*polylog_1_2 + 2*mB*polylog_m_1_2)/(8*mp.pi**(3/2)*mp.sqrt(t))

    def _n(n):
        gn = mp.exp(b*n/(t*mB))
        return mp.mp.sqrt(2)*b*(4*b*n*gn - 2*b*n + 2*n*gn - 2*n + t*mB*gn - t*mB)*z**n/(8*mp.pi**(3/2)*mp.sqrt(n)*mp.sqrt(t)*(b + 1)**(1/4)*(mp.exp(2*b*n/(t*mB)) - 2*gn + 1))
    return _0 + mp.nsum(_n, [1,mp.inf], steps = [10, 2])


def dEdT_particles( t, x, b):
    
    mB = mp.sqrt(b + 1)
    z = mp.exp(x/t - mB/t)
    polylog_1_2 = mp.polylog(1/2, z)
    polylog_3_2= mp.polylog(3/2, z)
    polylog_m_1_2 = mp.polylog(-1/2, z)

    _0 = mp.sqrt(2)*b*(b + 1)**(1/4)*(2*t**2*polylog_3_2 - 2*t*(x - mB)*polylog_1_2 + t*(t*polylog_3_2 + 2*mB*polylog_1_2) - 4*mB*(x - mB)*polylog_m_1_2)/(16*mp.pi**(3/2)*t**(3/2))

    def _n(n):
        gn = mp.exp(b*n/(t*mB))
        g2 = mp.exp(2*b*n/(t*mB))
        return mp.sqrt(2)*b*(-4*b*n*(1 - gn)*(4*b*n*gn - 2*b*n + 2*n*gn - 2*n + t*mB*gn - t*mB)*gn - 2*n*mB*(x - mB)*(g2 - 2*gn + 1)*(4*b*n*gn - 2*b*n + 2*n*gn - 2*n + t*mB*gn - t*mB) + t*mB*(g2 - 2*gn + 1)*(4*b*n*gn - 2*b*n + 2*n*gn - 2*n + t*mB*gn - t*mB) - 2*(2*b*n**2*(2*b + 1)*gn + b*n*t*mB*gn + t**2*(1 - gn)*(b + 1))*(g2 - 2*gn + 1))*z**n/(16*mp.pi**(3/2)*n**(3/2)*t**(3/2)*(b + 1)**(3/4)*(g2 - 2*gn + 1)**2)

    return _0 + mp.nsum(_n, [1, mp.inf], steps = [10, 2])


def dEdT(t, x , b):
    return dEdT_particles(t, x, b) + dEdT_particles(t, - x, b)

def dEdX(t, x , b):
    return dEdX_particles(t, x, b) - dEdX_particles(t, - x, b)




#####################################################################################################################3


#Mejores aproximaciones a campo bajo
#Llevadas ade Wolfram a python por chat gpt
#No funcionan al parecer



def dEdT_approx(t, x, b):
    m_B = mp.sqrt(1 + b)
    m_B2 = m_B**2
    prefactor = 1 / (8 * mp.sqrt(2) * mp.pi**(3/2) * t**(3/2) * mp.sqrt(m_B))
    
    term1 = 3 * t**3 * mp.polylog(2.5, mp.exp((x - m_B)/t)) * m_B2
    term2 = 12 * t**3 * mp.polylog(2.5, mp.exp((b + (x - m_B) * m_B)/(t * m_B))) * m_B2
    term3 = 4 * b * mp.polylog(-0.5, mp.exp((x - m_B)/t)) * m_B2 * (-x + m_B)
    term4 = 8 * t**2 * mp.polylog(1.5, mp.exp((b + (x - m_B) * m_B)/(t * m_B))) * m_B * (b + m_B2)
    term5 = t**2 * mp.polylog(1.5, mp.exp((x - m_B)/t)) * m_B * (-b - 6 * x * m_B + 4 * m_B2)
    term6 = -2 * t * mp.polylog(0.5, mp.exp((x - m_B)/t)) * (2 * b**2 + m_B * (3 * b * x - 2 * m_B * (b - x * m_B + m_B2)))
    
    return prefactor * (term1 + term2 + term3 + term4 + term5 + term6)




def dEdX_approx(t, x, b):
    m_B = mp.sqrt(1 + b)
    m_B2 = m_B**2
    numerator = mp.sqrt(m_B) * (
        2 * b * mp.polylog(-0.5, mp.exp((x - m_B)/t)) * m_B +
        3 * t**2 * mp.polylog(1.5, mp.exp((x - m_B)/t)) * m_B +
        t * mp.polylog(0.5, mp.exp((x - m_B)/t)) * (3 * b + 2 * m_B2)
    )
    denominator = 4 * mp.sqrt(2) * mp.pi**(3/2) * mp.sqrt(t)
    
    return numerator / denominator


def dNdT_approx(t, x, b):
    m_B = mp.sqrt(1 + b)
    m_B2 = m_B**2
    sqrt_m_B = mp.sqrt(m_B)

    exp1 = mp.exp((x - m_B) / t)
    exp2 = mp.exp((x + b/m_B - m_B) / t)

    term1 = t**2 * mp.polylog(1.5, exp1) * m_B
    term2 = 2 * t**2 * mp.polylog(1.5, exp2) * m_B
    term3 = 2 * b * mp.polylog(-0.5, exp1) * (-x + m_B)
    term4 = t * mp.polylog(0.5, exp1) * (b + 2 * m_B * (-x + m_B))

    numerator = sqrt_m_B * (term1 + term2 + term3 + term4)
    denominator = 4 * mp.sqrt(2) * mp.pi**(3/2) * t**(3/2)

    return numerator / denominator


def dNdX_approx(t, x, b):
    m_B = mp.sqrt(1 + b)
    sqrt_m_B = mp.sqrt(m_B)
    exp1 = mp.exp((x - m_B) / t)
    
    term1 = b * mp.polylog(-0.5, exp1)
    term2 = t * mp.polylog(0.5, exp1) * m_B

    numerator = sqrt_m_B * (term1 + term2)
    denominator = 2 * mp.sqrt(2) * mp.pi**(3/2) * mp.sqrt(t)
    
    return numerator / denominator



####################################################################################################333



def Cv(t, x, b):
    return dEdT(t, x, b) - dEdX(t, x, b) * dNdT(t, x, b) / dNdX(t, x, b)


def Cv_particles( t, x, b):
    return dEdT_particles(t,x,b) - dEdX_particles(t , x, b) * dNdT_particles(t,x,b) / dNdX_particles(t,x,b)


def _chat_gpt_translated_Cv_app_particles( t, x, b):
    return dEdT_approx(t,x,b) - dEdX_approx(t , x, b) * dNdT_approx(t,x,b) / dNdX_approx(t,x,b)


def Cv_app_particles( t, x, b):
    mB_t = mp.sqrt(1 + b) * t

    z =  mp.exp((-mp.sqrt(1 + b) + x) / t)
    g_m_1_2 = mp.polylog(- 1/2, z)
    g_1_2 = mp.polylog( 1/2, z)
    g_3_2 = mp.polylog( 3/2, z)
    g_5_2 = mp.polylog( 5/2, z)

    A0 = mB_t ** (5/2) * (- 9 * g_3_2 ** 2 + 15 * g_1_2 * g_5_2)
    A1 = mB_t ** (3/2) * (- 3 * g_1_2 * g_3_2 + 15 * g_m_1_2 * g_5_2)
    A2 = mB_t ** (1/2) * (- g_1_2 ** 2 + 3 * g_m_1_2 * g_3_2)

    num = A0 + b * A1 + b**2 * A2

    den = 4 * (2 * mp.pi)**(3/2) * (mB_t * g_1_2 + b * g_m_1_2)

    return num / den 
