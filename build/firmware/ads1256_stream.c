/* ads1256_stream.c -- continuous ADS1256 streaming on a Raspberry Pi (Waveshare High-Precision AD/DA board), DC-coupled chain.
 *
 * STATUS: written 2026-12-02, NOT compiled and NOT run on hardware in this session (no Pi, no compiler target here).
 *         The register map, commands, timing and the sinc5/data-rate numbers come from the TI SBAS288K datasheet (build/datasheet_facts.json, MEASURED);
 *         the Waveshare pin assignment (DRDY BCM17, CS BCM22, RST BCM18) is ASSUMED from the board's standard header: VERIFY against the silkscreen.
 *
 * Build:  gcc -O2 -o ads1256_stream ads1256_stream.c -lgpiod
 * Run:    sudo chrt -f 80 taskset -c 3 ./ads1256_stream 30000 > /dev/stdout     (pin to an isolated core: add isolcpus=3 to cmdline.txt)
 * Output: binary records on stdout, 12 bytes each, little endian: int32 code (sign-extended 24 bit), uint64 t_ns (CLOCK_MONOTONIC_RAW at DRDY).
 *         The sample COUNT is the clock (30,000 SPS = fCLKIN/256 by the ADC's own crystal); t_ns is used only to find gaps and to measure the
 *         true rate. A gap (dt > 1.5 periods) means a conversion was missed: the Python side logs it and flags the affected events.
 * Rate:   30,000 SPS (DRATE 0xF0, sinc5 -3 dB 6,106 Hz, datasheet Table 12) is the >= 16 kS/s requirement; 33.3 us per sample against ~12.5 us of SPI
 *         at 1.92 MHz (3 bytes) leaves ~20 us for the DRDY poll and syscall overhead: tight. If the log shows gaps, drop to DRATE 0xE0 (15,000 SPS, below the
 *         requirement) and say so in the record metadata.
 */
#define _GNU_SOURCE
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <fcntl.h>
#include <unistd.h>
#include <time.h>
#include <sched.h>
#include <sys/ioctl.h>
#include <linux/spi/spidev.h>
#include <gpiod.h>

#define PIN_DRDY 17
#define PIN_CS   22
#define PIN_RST  18
#define SPI_DEV  "/dev/spidev0.0"
#define SPI_HZ   1920000          /* <= fCLKIN/4 = 1.92 MHz (t1 >= 4 tCLKIN) */

/* commands */
#define CMD_WAKEUP 0x00
#define CMD_RDATAC 0x03
#define CMD_SDATAC 0x0F
#define CMD_RREG   0x10
#define CMD_WREG   0x50
#define CMD_SELFCAL 0xF0
#define CMD_SYNC   0xFC
#define CMD_RESET  0xFE
/* registers */
#define REG_STATUS 0x00
#define REG_MUX    0x01
#define REG_ADCON  0x02
#define REG_DRATE  0x03

static int spi_fd;
static struct gpiod_chip *chip;
static struct gpiod_line *l_drdy, *l_cs, *l_rst;

static inline uint64_t now_ns(void) { struct timespec t; clock_gettime(CLOCK_MONOTONIC_RAW, &t); return (uint64_t)t.tv_sec * 1000000000ull + t.tv_nsec; }

static void spi_xfer(const uint8_t *tx, uint8_t *rx, int n, int delay_us)
{
    struct spi_ioc_transfer tr = {0};
    tr.tx_buf = (unsigned long)tx; tr.rx_buf = (unsigned long)rx; tr.len = n; tr.speed_hz = SPI_HZ; tr.bits_per_word = 8; tr.delay_usecs = delay_us;
    if (ioctl(spi_fd, SPI_IOC_MESSAGE(1), &tr) < 1) { perror("spi"); exit(2); }
}

static void cmd(uint8_t c) { uint8_t rx; gpiod_line_set_value(l_cs, 0); spi_xfer(&c, &rx, 1, 0); gpiod_line_set_value(l_cs, 1); usleep(10); }

static void wreg(uint8_t reg, uint8_t val)
{
    uint8_t tx[3] = { CMD_WREG | reg, 0x00, val }, rx[3];
    gpiod_line_set_value(l_cs, 0); spi_xfer(tx, rx, 3, 0); gpiod_line_set_value(l_cs, 1); usleep(10);
}

static uint8_t rreg(uint8_t reg)
{
    uint8_t tx[2] = { CMD_RREG | reg, 0x00 }, rx[2] = {0}, d[1] = {0}, r[1];
    gpiod_line_set_value(l_cs, 0); spi_xfer(tx, rx, 2, 8 /* t6: >= 50 tCLKIN = 6.5 us */); spi_xfer(d, r, 1, 0); gpiod_line_set_value(l_cs, 1);
    return r[0];
}

static void wait_drdy_low(void) { while (gpiod_line_get_value(l_drdy) != 0) { /* busy poll on the isolated core */ } }

int main(int argc, char **argv)
{
    int rate = argc > 1 ? atoi(argv[1]) : 30000;
    uint8_t drate = rate >= 30000 ? 0xF0 : rate >= 15000 ? 0xE0 : rate >= 7500 ? 0xD0 : 0xC0;      /* Table 11 */
    const char *chipname = getenv("GPIOCHIP") ? getenv("GPIOCHIP") : "gpiochip0";                  /* Pi 5: gpiochip4 */
    struct sched_param sp = { .sched_priority = 80 };
    sched_setscheduler(0, SCHED_FIFO, &sp);                                                         /* ignore failure when not root */

    spi_fd = open(SPI_DEV, O_RDWR); if (spi_fd < 0) { perror("open spidev"); return 1; }
    uint8_t mode = SPI_MODE_1, bits = 8; uint32_t hz = SPI_HZ;                                      /* ADS1256: CPOL 0, CPHA 1 */
    ioctl(spi_fd, SPI_IOC_WR_MODE, &mode); ioctl(spi_fd, SPI_IOC_WR_BITS_PER_WORD, &bits); ioctl(spi_fd, SPI_IOC_WR_MAX_SPEED_HZ, &hz);

    chip = gpiod_chip_open_by_name(chipname); if (!chip) { perror("gpiochip"); return 1; }
    l_drdy = gpiod_chip_get_line(chip, PIN_DRDY); l_cs = gpiod_chip_get_line(chip, PIN_CS); l_rst = gpiod_chip_get_line(chip, PIN_RST);
    gpiod_line_request_input(l_drdy, "ads-drdy"); gpiod_line_request_output(l_cs, "ads-cs", 1); gpiod_line_request_output(l_rst, "ads-rst", 1);

    gpiod_line_set_value(l_rst, 0); usleep(1000); gpiod_line_set_value(l_rst, 1); usleep(10000);
    cmd(CMD_RESET); usleep(10000);
    cmd(CMD_SDATAC);
    wreg(REG_STATUS, 0x06);        /* ORDER 0 (MSB first), ACAL 1, BUFEN 1 (input buffer on: Zeff 10 MOhm; source impedance after the divider is ~7 kOhm) */
    wreg(REG_MUX, 0x01);           /* AIN0 (+) - AIN1 (-), differential */
    wreg(REG_ADCON, 0x00);         /* CLKOUT off, sensor detect off, PGA = 1 (+-5 V at VREF 2.5 V) */
    wreg(REG_DRATE, drate);
    cmd(CMD_SELFCAL); wait_drdy_low(); usleep(50);
    uint8_t st = rreg(REG_STATUS), dr = rreg(REG_DRATE);
    fprintf(stderr, "STATUS 0x%02X DRATE 0x%02X (requested 0x%02X)\n", st, dr, drate);
    if (dr != drate) { fprintf(stderr, "DRATE readback mismatch: check wiring/SPI mode\n"); return 3; }

    wait_drdy_low();
    cmd(CMD_RDATAC); usleep(7);   /* t6 >= 50 tCLKIN = 6.5 us before the first SCLK */

    static uint8_t buf[12 * 4096]; int nb = 0;
    uint8_t tx[3] = {0}, rx[3];
    for (;;) {
        wait_drdy_low();
        uint64_t t = now_ns();
        gpiod_line_set_value(l_cs, 0); spi_xfer(tx, rx, 3, 0); gpiod_line_set_value(l_cs, 1);
        int32_t code = ((int32_t)rx[0] << 16) | ((int32_t)rx[1] << 8) | rx[2];
        if (code & 0x800000) code |= ~0xFFFFFF;                 /* sign-extend 24-bit two's complement */
        memcpy(buf + 12 * nb, &code, 4); memcpy(buf + 12 * nb + 4, &t, 8);
        if (++nb == 4096) { if (write(1, buf, sizeof buf) < 0) return 4; nb = 0; }
        while (gpiod_line_get_value(l_drdy) == 0) { /* wait for DRDY to go high again so one conversion is read once */ }
    }
}
